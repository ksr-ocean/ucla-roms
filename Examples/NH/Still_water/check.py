"""Water at rest with a level surface must stay at rest, also beside land.

usage:  python check.py [--launch "mpirun -n 4"] [--roms ./roms]
Needs numpy and netCDF4. Runs six hours, prints the largest speeds and PASS or
FAIL. See readme.txt.
"""
import argparse, re, shlex, subprocess, sys
from pathlib import Path
import netCDF4 as nc
import numpy as np

HERE = Path(__file__).resolve().parent
# Rounding of the pressure force, g*h*1e-16/dx, acting for six hours is 1e-11 m/s.
LIMIT = 1e-10


def glue(files, name, rec):
    """Join the tiles of one record along x and y."""
    tiles = {}
    for f in files:
        with nc.Dataset(f) as d:
            d.set_auto_mask(False)
            p = d.getncattr("partition") if "partition" in d.ncattrs() else (0, 1, 1, 1)
            tiles[int(p[3]), int(p[2])] = d[name][rec]
    js, is_ = (sorted({k[n] for k in tiles}) for n in (0, 1))
    return np.concatenate([np.concatenate([tiles[j, i] for i in is_], -1) for j in js], -2)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--launch")
    p.add_argument("--roms", type=Path, default=HERE/"roms")
    a = p.parse_args()
    par = (HERE/"param.opt").read_text()
    if re.search(r"ini_slosh *= *\.true\.", par):
        raise SystemExit("ini_slosh=.true. does not start from rest: nothing to check")
    npx, npy = (int(re.search(rf"\b{k} *= *(\d+)", par)[1]) for k in ("NP_XI", "NP_ETA"))
    for f in HERE.glob("still_*.nc"):
        f.unlink()
    with open(HERE/"run.log", "w") as log:
        subprocess.run(shlex.split(a.launch or f"mpirun -n {npx*npy}") + [str(a.roms.resolve()), "still_water.in"],
                       cwd=HERE, stdout=log, stderr=log)
    files = sorted(HERE.glob("still_his*.nc"))
    if not files:
        raise SystemExit("no output, see run.log")
    with nc.Dataset(files[0]) as d:
        records = len(d.dimensions["time"])
    if records < 7:
        raise SystemExit(f"only {records} of 7 hourly records, see run.log")
    print("largest speed [m/s]   gentle slope (island)   depth step (wall)   vertical")
    top = 0.
    for r in range(records):
        u, v, w = (abs(glue(files, k, r)).max(0) for k in "uvw")
        if not all(np.isfinite(x).all() for x in (u, v, w)):
            raise SystemExit(f"hour {r}: not finite\nFAIL")
        n = min(u.shape[0], v.shape[0]), min(u.shape[1], v.shape[1])
        uv = np.maximum(u[:n[0], :n[1]], v[:n[0], :n[1]])
        y, x = np.indices(n)
        near = np.hypot(x - n[1]/2, y - n[0]/2)*200. < 2000.
        print(f"hour {r}          {uv[near].max():18.1e} {uv[~near].max():19.1e} {w.max():16.1e}")
        top = max(top, u.max(), v.max(), w.max())
    print("PASS" if top < LIMIT else "FAIL")
    return int(top >= LIMIT)


if __name__ == "__main__":
    sys.exit(main())
