"""Photon budget of the idealized subcycling tests from the snapshots only (official RAMSES outputs, riker 2026-12-28).

For every output of a run (leaf cells):
  E      = Q t                                    photons emitted by the namelist source (constant rate Q)
  N_L    = sum over leaf cells of level L of Np dV  photons in flight, per level
  N_HII  = sum x_HII n_H dV                        ionised atoms
  Rdot   = sum alpha_B(T) n_e n_HII dV            case-B recombination rate (rt_otsa: no re-emission); n_e = n_HII (pure H)
  R      = int Rdot dt (trapezoid between outputs)
  residual = E - N_flight - (N_HII - N_HII(0)) - R      (photons created (<0) or destroyed (>0) by the scheme)
Transparent runs (sigma = 0): N_HII and R stay ~constant, so residual = E - N_flight exactly up to round-off.
Results cached as <run>/budget.npz (recomputed when outputs are newer).
usage: python budget.py RUNDIR/<run> [...]      (prints a summary line per run)
"""
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools"))
import ramses_io as R  # noqa: E402

MH, KB = 1.6605390e-24, 1.3806490e-16       # RAMSES amr/constants.f90
MYR = 3.1557e13                             # units_time of the namelists [s]
Q = 5e48                                    # rt_n_source [photons/s]


def alpha_B(T):
    """Case-B H recombination coefficient, Hui & Gnedin 1997 as in rt/coolrates_module.f90."""
    lam = 315614.0 / T
    return 2.753e-14 * lam**1.5 / (1.0 + (lam / 2.740)**0.407)**2.242


def snapshot(outdir):
    info = R.read_info(outdir)
    c = R.read_cells(outdir, nproc=8)
    ul, ud, ut = info["unit_l"], info["unit_d"], info["unit_t"]
    V = (c["dx"] * info["boxlen"] * ul)**3
    nH = c["density"] * ud / MH                              # X = 1
    xname = R.hydro_names(outdir)[int(info["iIons"]) - 1]          # first ion fraction (x_HII), after any metals
    x = c[xname]
    mu = 1.0 / (1.0 + x)
    T = c["pressure"] / c["density"] * MH / KB * (ul / ut)**2 * mu
    N = R.photons(c, info)
    lmin, lmax = int(info["levelmin"]), int(info["levelmax"])
    NL = np.array([N[c["level"] == L].sum() for L in range(lmin, lmax + 1)])
    return dict(t=info["time"] * ut / MYR, NL=NL, NHII=np.sum(x * nH * V),
                Rdot=np.sum(alpha_B(T) * (x * nH)**2 * V), Tmin=T.min(), Tmax=T.max(),
                levels=np.arange(lmin, lmax + 1))


def budget(run):
    outs = sorted(glob.glob(f"{run}/output_*"))
    cache = f"{run}/budget.npz"
    if os.path.exists(cache) and len(outs) and os.path.getmtime(cache) > max(os.path.getmtime(o) for o in outs):
        z = np.load(cache)
        if len(z["t"]) == len(outs):
            return {k: z[k] for k in z.files}
    rows = [snapshot(o) for o in outs]
    d = {k: np.array([r[k] for r in rows]) for k in ("t", "NL", "NHII", "Rdot", "Tmin", "Tmax")}
    d["levels"] = rows[0]["levels"]
    t = d["t"] * MYR
    d["E"] = Q * t
    d["R"] = np.concatenate([[0.0], np.cumsum(0.5 * (d["Rdot"][1:] + d["Rdot"][:-1]) * np.diff(t))])
    d["Nf"] = d["NL"].sum(1)
    d["res"] = d["E"] - d["Nf"] - (d["NHII"] - d["NHII"][0]) - d["R"]
    np.savez(cache, **d)
    return d


if __name__ == "__main__":
    for run in sys.argv[1:]:
        d = budget(run.rstrip("/"))
        i = -1
        E = d["E"][i]
        print(f"{os.path.basename(run.rstrip('/'))}: {len(d['t'])} outputs, t = {d['t'][i]:.3f} Myr, "
              f"N_flight/E = {d['Nf'][i] / E:.5f}, dN_HII/E = {(d['NHII'][i] - d['NHII'][0]) / E:.5f}, "
              f"R/E = {d['R'][i] / E:.5f}, residual/E = {d['res'][i] / E:+.5f}, "
              f"T = {d['Tmin'].min():.4g}-{d['Tmax'].max():.4g} K")
