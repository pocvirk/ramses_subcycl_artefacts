"""Global history and photon budget of a box B reionization run, from its snapshots (official RAMSES-RT, riker 2026-12-28).

Per output (pure H, X = 1, physical cgs), cached as <run>/history/out_NNNNN.json:
  x_HII (volume, mass weighted), N_H, N_HII, N_gamma (photons in flight; photon_flux_01 = rt_c Np),
  R_A, R_B = sum alpha_A/B(T) n_e n_HII dV  (Hui & Gnedin 1997, as rt/coolrates_module.f90; rt_otsa = .false. ->
             RAMSES uses alpha_A and re-emits (A - B) locally, so the net photon sink is case B)
  C = sum beta(T) n_e n_HI dV  (collisional ionizations, HG97)
  M*, N*, E = photons emitted by all stars so far, Ndot_int = current emission rate, computed exactly as
  rt/rt_spectra.f90 does: cumulative photons per Msun of the SED table (sed/) at the star's age, times the
  initial mass (m / (1 - eta_sn) once age > t_sne).
Then per interval between outputs: closure = (Delta N_HII + Delta N_gamma + int R_B dt - int C dt) / Delta E  (= 1 if the
scheme conserves photons; > 1 photons created, < 1 lost).
usage: python history.py RUNDIR [--nproc 16]       (prints the table; writes RUNDIR/history/history.json)
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools"))
import ramses_io as R  # noqa: E402

MH, KB = 1.6605390e-24, 1.3806490e-16      # RAMSES amr/constants.f90
H_PL, C_CGS, LSUN = 6.6260702e-27, 2.99792458e10, 3.828e33
MSUN, MYR, MPC = 1.98892e33, 3.15576e13, 3.08567758e24
ETA_SN, T_SNE = 0.2, 10.0                   # namelist (make_nml.py)


def rates(T):
    lam = 2 * 157807.0 / T
    aA = 1.269e-13 * lam**1.503 / (1 + (lam / 0.522)**0.470)**1.923
    aB = 2.753e-14 * lam**1.500 / (1 + (lam / 2.740)**0.407)**2.242
    beta = 21.11 * T**-1.5 * np.exp(-lam / 2) * lam**-1.089 / (1 + (lam / 0.354)**0.874)**1.101
    return aA, aB, beta


def sed_cumulative(seddir):
    """age [Myr], cumulative ionizing photons per Msun up to that age (single metallicity bin)."""
    ages = np.loadtxt(f"{seddir}/age_bins.dat", skiprows=1) / 1e6
    rec = R._records(f"{seddir}/all_seds.dat")
    nlam, nage = rec[0].view(np.int32)
    lam = rec[1].view(np.float64)
    ion = lam <= 1e8 * H_PL * C_CGS / (13.6 * 1.602176634e-12)
    q = np.array([1e-8 / (H_PL * C_CGS) * LSUN * np.trapezoid((rec[2 + i].view(np.float64) * lam)[ion], lam[ion])
                  for i in range(nage)])                                   # photons/s/Msun
    cum = np.concatenate([[0], np.cumsum(0.5 * (q[1:] + q[:-1]) * np.diff(ages) * MYR)])
    return ages, q, cum


def t_phys(a, om, ol, H0):
    """proper time since a -> 0 [Myr] (flat, matter + Lambda)."""
    ag = np.geomspace(1e-5, max(np.max(a), 1e-5), 4000)
    f = 1 / (ag * np.sqrt(om / ag**3 + ol))
    t = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(ag))])
    return np.interp(a, ag, t) / (H0 * 1e5 / MPC) / MYR


def t_today(om, ol, H0):
    return t_phys(1.0, om, ol, H0)


def snapshot(outdir, ages, q, cum, nproc):
    info = R.read_info(outdir)
    c = R.read_cells(outdir, nproc=nproc)
    ud, ul, ut, a = info["unit_d"], info["unit_l"], info["unit_t"], info["aexp"]
    V = (c["dx"] * info["boxlen"] * ul)**3
    x = np.clip(c[R.hydro_names(outdir)[int(info["iIons"]) - 1]], 0, 1)
    nH = c["density"] * ud / MH
    nHII, nHI = x * nH, (1 - x) * nH
    T = np.maximum(c["pressure"] / c["density"] * (ul / ut)**2 * MH / KB / (1 + x), 1.0)
    aA, aB, beta = rates(T)
    Ng = R.photons(c, info)
    res = dict(a=a, z=1 / a - 1, N_H=float(np.sum(nH * V)), N_HII=float(np.sum(nHII * V)), N_gamma=float(Ng.sum()),
               R_A=float(np.sum(aA * nHII**2 * V)), R_B=float(np.sum(aB * nHII**2 * V)), C=float(np.sum(beta * nHII * nHI * V)),
               xHII_V=float(np.sum(x * V) / V.sum()), xHII_M=float(np.sum(nHII * V) / np.sum(nH * V)), ncell=int(len(V)),
               ncell_level={int(L): int(np.sum(c["level"] == L)) for L in np.unique(c["level"])})
    p = R.read_particles(outdir, nproc=nproc)
    st = p["family"] == 2
    om, ol, H0 = info["omega_m"], info["omega_l"], info["H0"]
    if st.any():
        # rt_star forces use_proper_time: birth_time = proper time in units of 1/H0, origin today
        tnow = t_phys(a, om, ol, H0)
        tb = t_today(om, ol, H0) + p["birth_time"][st] / (H0 * 1e5 / MPC) / MYR
        age = np.maximum(tnow - tb, 0)
        m = p["mass"][st] * ud * ul**3 / MSUN
        mi = np.where(age > T_SNE, m / (1 - ETA_SN), m)
        res.update(E=float(np.sum(mi * np.interp(age, ages, cum))), Ndot_int=float(np.sum(mi * np.interp(age, ages, q))),
                   Mstar=float(m.sum()), Mstar_init=float(mi.sum()), nstar=int(st.sum()), age_min=float(age.min()))
    else:
        res.update(E=0.0, Ndot_int=0.0, Mstar=0.0, Mstar_init=0.0, nstar=0)
    res["t"] = float(t_phys(a, om, ol, H0))
    return res


def history(run, nproc=16):
    os.makedirs(f"{run}/history", exist_ok=True)
    ages, q, cum = sed_cumulative(f"{run}/sed")
    rows = []
    for o in sorted(glob.glob(f"{run}/output_*")):
        n = int(re.search(r"output_(\d+)", o).group(1))
        if not os.path.exists(f"{o}/info_{n:05d}.txt") or not glob.glob(f"{o}/part_{n:05d}.out*"):
            continue
        js = f"{run}/history/out_{n:05d}.json"
        if not os.path.exists(js):
            r = snapshot(o, ages, q, cum, nproc)
            r["nout"] = n
            json.dump(r, open(js, "w"))
        rows.append(json.load(open(js)))
    rows.sort(key=lambda r: r["a"])
    for i in range(1, len(rows)):
        r0, r1 = rows[i - 1], rows[i]
        dt = (r1["t"] - r0["t"]) * MYR
        dE = r1["E"] - r0["E"]
        rec = 0.5 * (r0["R_B"] + r1["R_B"]) * dt
        col = 0.5 * (r0["C"] + r1["C"]) * dt
        r1["closure"] = (r1["N_HII"] - r0["N_HII"] + r1["N_gamma"] - r0["N_gamma"] + rec - col) / dE if dE > 0 else np.nan
        r1["closure_noC"] = (r1["N_HII"] - r0["N_HII"] + r1["N_gamma"] - r0["N_gamma"] + rec) / dE if dE > 0 else np.nan
        r1["dE"], r1["int_RB"], r1["int_C"] = dE, rec, col
    json.dump(rows, open(f"{run}/history/history.json", "w"), indent=1)
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--nproc", type=int, default=16)
    A = ap.parse_args()
    for r in history(A.run.rstrip("/"), A.nproc):
        print(f"nout {r['nout']:3d} z {r['z']:6.2f} xV {r['xHII_V']:.4f} xM {r['xHII_M']:.4f} M* {r['Mstar']:.3e} "
              f"E {r['E']:.3e} Ng/E {r['N_gamma'] / max(r['E'], 1):.3f} closure {r.get('closure', np.nan):.3f} "
              f"(no C {r.get('closure_noC', np.nan):.3f}) ncell {r['ncell']}")
