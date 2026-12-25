"""KPP must mix the same whether rain enters as water or as the salt and
heat flux which changes the top cell equally. Evaporation must deepen the
layer.

usage:  python check.py [--launch "mpirun -n 6"] [--roms ./roms]
Needs numpy and netCDF4. Writes one folder per case, prints PASS or FAIL.
See readme.txt.
"""
import argparse, re, shlex, subprocess, sys
from pathlib import Path
import netCDF4 as nc
import numpy as np

HERE = Path(__file__).resolve().parent
TAIR, RHO0, CP = 27.5, 1025., 3985.
CASES = {"rain": 3., "rain_flux": 3., "dry": 0., "evap": -3., "evap_flux": -3.}  # cm/day


def forcing(folder, water, lwrad_t, lwrad, dims, np_xi, np_eta):
    """One file per rank; the edge ranks also hold the outer rim."""
    llm, mmm = dims
    for r in range(np_xi*np_eta):
        i, j = r % np_xi, r//np_xi
        nx = llm//np_xi + (i == 0) + (i == np_xi-1)
        ny = mmm//np_eta + (j == 0) + (j == np_eta-1)
        name = f"frc.{r}.nc" if np_xi*np_eta > 1 else "frc.nc"
        with nc.Dataset(folder/name, "w") as d:
            d.createDimension("xi_rho", nx)
            d.createDimension("eta_rho", ny)
            for t, v in dict(time=[-1., 9.], rad_time=lwrad_t, sss_time=[-1., 9.]).items():
                d.createDimension(t, len(v))
                d.createVariable(t, "f8", (t,))[:] = v
            for k, t, v in (("uwnd", "time", 4.), ("vwnd", "time", 0.), ("Tair", "time", TAIR),
                            ("qair", "time", .021), ("rain", "rad_time", water), ("swrad", "rad_time", 0.),
                            ("lwrad", "rad_time", np.reshape(lwrad, (-1, 1, 1))), ("sss", "sss_time", 0.)):
                d.createVariable(k, "f8", (t, "eta_rho", "xi_rho"))[:] = v


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--launch")
    p.add_argument("--roms", type=Path, default=HERE/"roms")
    a = p.parse_args()
    par = (HERE/"param.opt").read_text()
    llm, mmm, nz, npx, npy = (int(re.search(rf"\b{k} *= *(\d+)", par)[1]) for k in ("LLm", "MMm", "N", "NP_XI", "NP_ETA"))
    launch = shlex.split(a.launch or f"mpirun -n {npx*npy}")
    z = (np.arange(nz) + .5)*200/nz - 200
    out = {}
    for c, water in CASES.items():
        d = HERE/("run_" + c)
        d.mkdir(exist_ok=True)
        for f in d.glob("*.nc"):
            f.unlink()
        inp, t, lw = (HERE/"rain.in").read_text(), np.array([-1., 9.]), np.array([440., 440.])
        if c.endswith("_flux"):    # no water: salt flux -W*S by restoring to S=0, heat flux W*(Tair-T) as radiation
            S, T, _, hours = out[c[:-5]]
            t = np.r_[-1., hours/24., 9.]
            lw = 440. + RHO0*CP*water/8.64e6*(TAIR - np.r_[T[0, -1], T[:, -1], T[-1, -1]])
            inp = re.sub(r"(SSS_correction:.*\n) *\S+", rf"\g<1> {water}", inp)
            water = 0.
        forcing(d, water, t, lw, (llm, mmm), npx, npy)
        (d/"rain.in").write_text(inp)
        with open(d/"run.log", "w") as log:
            subprocess.run(launch + [str(a.roms.resolve()), "rain.in"], cwd=d, stdout=log, stderr=log)
        f = sorted(d.glob("rain_his*.nc"))
        if not f:
            raise SystemExit(f"{c}: no output, see {d}/run.log")
        with nc.Dataset(f[0]) as n:
            out[c] = [np.ma.filled(n[k][..., 2, 2], np.nan).astype("f8") for k in ("salt", "temp", "hbls")]
            out[c].append(np.ma.filled(n["ocean_time"][:], np.nan)/3600)
        if len(out[c][0]) < 49 or not np.isfinite(out[c][0]).all():
            raise SystemExit(f"{c}: did not finish, see {d}/run.log")

    print("after 48 h    salinity and temperature of the top 2 m    KPP depth, mean of day 2")
    for c, (S, T, hb, _) in out.items():
        print(f"{c:12s} {S[-1, -1]:12.4f} {T[-1, -1]:12.4f} {hb[25:].mean():24.1f} m")
    ok = True
    for c in ("rain", "evap"):
        S, F = out[c][0], out[c + "_flux"][0]
        # The water lifts the levels by its own depth; the fluxes do not.
        tol = 2*abs(CASES[c])/100*2*abs(np.diff(F, axis=1)/2.).max()
        diff = abs(S - F).max()
        ok &= diff < tol
        print(f"{c}: largest salinity difference between water and fluxes {diff:.5f}, allowed {tol:.5f}")
    dry, evap, rain = (out[c][2][25:].mean() for c in ("dry", "evap", "rain"))
    ok &= evap > dry > rain
    print(f"KPP depth: rain {rain:.1f} m < no water {dry:.1f} m < evaporation {evap:.1f} m: {evap > dry > rain}")
    print("PASS" if ok else "FAIL")
    return int(not ok)


if __name__ == "__main__":
    sys.exit(main())
