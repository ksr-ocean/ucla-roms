"""Volume and salt of a basin filled by a river, a pipe and rain.

usage:  python check.py [--launch "mpirun -n 4"] [--roms ./roms] [--read]
Needs numpy and netCDF4. Runs 40 minutes (--read: only reads the restart files)
and prints PASS or FAIL. See readme.txt.
"""
import argparse, re, shlex, subprocess, sys
from pathlib import Path
import netCDF4 as nc
import numpy as np

HERE = Path(__file__).resolve().parent
RIVER, PIPE, DX = 500., 200., 1.e4/80          # m3/s, m3/s, m (ana_*.h, ana_grid.h)
LIMIT = 1e-11                                  # relative
HC = 250.                                      # river_rain.in, THETA_S = THETA_B = 0


def glue(files, name, rec):
    """Join the tiles of one record along x and y."""
    tiles = {}
    for f in files:
        with nc.Dataset(f) as d:
            d.set_auto_mask(False)
            p = d.getncattr("partition") if "partition" in d.ncattrs() else (0, 1, 1, 1)
            v = d[name]
            tiles[int(p[3]), int(p[2])] = v[rec] if "time" in v.dimensions else v[:]
    js, is_ = (sorted({k[n] for k in tiles}) for n in (0, 1))
    return np.concatenate([np.concatenate([tiles[j, i] for i in is_], -1) for j in js], -2)


def layers(h, z, n):
    """Layer thickness as set_depth.F for THETA_S = THETA_B = 0, where the stretching is C(s) = -s**2."""
    s = (np.arange(n + 1) - n)[:, None, None]/n
    return np.diff(z + (z + h)*(HC*s - s**2*h)/(HC + h), axis=0)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--launch")
    p.add_argument("--roms", type=Path, default=HERE/"roms")
    p.add_argument("--read", action="store_true")
    a = p.parse_args()
    par = (HERE/"param.opt").read_text()
    val = lambda k: float(re.search(rf"\b{k} *= *([-+.\deE]+)", par)[1])
    rain, s0, t0 = val("rain"), val("s_all"), val("t_all")
    if not a.read:
        for f in HERE.glob("fill_*.nc"):
            f.unlink()
        with open(HERE/"run.log", "w") as log:
            subprocess.run(shlex.split(a.launch or f"mpirun -n {int(val('NP_XI')*val('NP_ETA'))}") + [str(a.roms.resolve()), "river_rain.in"],
                           cwd=HERE, stdout=log, stderr=log)
    grd, rst = sorted(HERE.glob("fill_grd*.nc")), sorted(HERE.glob("fill_rst*.nc"))
    if not rst:
        raise SystemExit("no restart file, see run.log")
    sea, h = glue(grd, "mask_rho", 0) > 0, glue(grd, "h", 0)
    sea[[0, -1]] = sea[:, [0, -1]] = False
    with nc.Dataset(rst[0]) as d:
        t = d["ocean_time"][:]
    bad = 0
    for r in range(len(t)):
        z, s, T = (glue(rst, k, r) for k in ("zeta", "salt", "temp"))
        depth = layers(h, z, s.shape[0])
        inflow = (RIVER + PIPE + rain*sea.sum()*DX**2)*t[r]
        gain = (z*sea).sum()*DX**2
        salt = (s*depth*sea).sum()*DX**2/s0 - (h*sea).sum()*DX**2
        ev, es = gain/inflow - 1., salt/((RIVER + PIPE)*t[r]) - 1.
        ds, dT = (abs(x[:, sea] - x0).max() for x, x0 in ((s, s0), (T, t0)))
        print(f"{t[r]:7.0f} s   water gained {gain:.6e} m3, error {ev:+.1e}   salt gained, error {es:+.1e}"
              f"   salinity up to {s[:, sea].max() - s0:+.1e}, {s[:, sea].min() - s0:+.1e} from the start, temperature {dT:.1e}")
        ok = abs(ev) < LIMIT and abs(es) < 100*LIMIT and np.isfinite(gain)
        if rain == 0:
            ok = ok and ds < 1e-9 and dT < 1e-9
        bad += not ok
    print("FAIL" if bad else "PASS")
    return int(bad > 0)


if __name__ == "__main__":
    sys.exit(main())
