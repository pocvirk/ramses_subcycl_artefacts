"""Figure of the idealized subcycling tests (official RAMSES), from budget.py caches (riker 2026-12-28).
Row 1, transparent runs (sigma = 0): (N_flight - Q t) / Q t against the light-travel distance c_red t
  (the transparent problem has no other time scale, so 0.01 c and 0.1 c must overlay exactly).
Row 2, Stromgren runs: budget residual (Q t - N_flight - Delta N_HII - R) / Q t, and N_HII relative to rt_nsubcycle = 1.
usage: python plot_ideal.py RUNDIR out.png
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from budget import budget  # noqa: E402

C_KPC_MYR = 306.6                                    # c in kpc/Myr
COL = {"1": "#257de0", "100": "#f47230", "10": "#00b894"}   # categorical slots 1-3, fixed per rt_nsubcycle
LS = {"0.01": "-", "0.1": "--"}
top, png = sys.argv[1], sys.argv[2]


def get(name):
    run = f"{top}/{name}"
    if not os.path.isdir(run) or not any(f.startswith("output_") for f in os.listdir(run)):
        return None
    d = budget(run)
    return d if len(d["t"]) >= 2 else None


fig, ax = plt.subplots(2, 3, figsize=(16, 8.5), constrained_layout=True)
for j, cfg in enumerate("AB"):
    a = ax[0, j]
    for c in ("0.01", "0.1"):
        for n in ("1", "100"):
            d = get(f"T{cfg}_c{c}_n{n}")
            if d is None:
                continue
            ok = d["E"] > 0
            a.plot(d["t"][ok] * float(c) * C_KPC_MYR, (d["Nf"][ok] / d["E"][ok] - 1) * 100, LS[c], color=COL[n],
                   marker="o" if n == "100" else None, ms=4, lw=2, label=f"c = {c} c, rt_nsubcycle = {n}")
    a.axhline(0, color="0.6", lw=0.8)
    a.set_xlabel("light-travel distance c_red t [kpc]")
    a.set_ylabel("(photons in flight - Q t) / Q t  [%]")
    where = "refinement centred on the source" if cfg == "A" else "refinement centred 5 kpc away"
    a.set_title(f"transparent ({where})", fontsize=10)
    a.legend(fontsize=8, frameon=False)

# per-level census at the last output, transparent runs, 0.1 c
a = ax[0, 2]
w, xs = 0.2, np.arange(3)
k = 0
for cfg in "AB":
    for n in ("1", "100"):
        d = get(f"T{cfg}_c0.1_n{n}")
        if d is None:
            continue
        a.bar(xs + (k - 1.5) * w, d["NL"][-1] / d["E"][-1], w * 0.9, color=COL[n], alpha=1.0 if cfg == "A" else 0.55,
              label=f"{cfg}, rt_nsubcycle = {n}")
        k += 1
a.set_xticks(xs, ["L5 (coarse)", "L6", "L7 (finest)"])
a.set_ylabel("photons in flight on the level / Q t")
a.set_title("transparent, 0.1 c: photons per level at the last output", fontsize=10)
a.legend(fontsize=8, frameon=False)

for j, cfg in enumerate("AB"):
    a = ax[1, j]
    for c in ("0.01", "0.1"):
        for n in ("1", "10", "100"):
            d = get(f"S{cfg}_c{c}_n{n}")
            if d is None:
                continue
            ok = d["E"] > 0
            a.plot(d["t"][ok], d["res"][ok] / d["E"][ok] * 100, LS[c], color=COL[n], lw=2,
                   label=f"c = {c} c, rt_nsubcycle = {n}")
    a.axhline(0, color="0.6", lw=0.8)
    a.set_xlabel("t [Myr]")
    a.set_ylabel("photons lost (+) / created (-) by the scheme, / Q t  [%]")
    a.set_title(f"Stromgren, config {cfg}: Q t - N_flight - dN_HII - recombinations", fontsize=10)
    a.legend(fontsize=8, frameon=False)

a = ax[1, 2]
for cfg, ls in (("A", "-"), ("B", ":")):
    c = "0.01"                                          # 0.1 c is indistinguishable (same subcycle counts, see row 2)
    ref = get(f"S{cfg}_c{c}_n1")
    if ref is None:
        continue
    for n in ("10", "100"):
        d = get(f"S{cfg}_c{c}_n{n}")
        if d is None:
            continue
        ok = d["t"] > 2
        rr = np.interp(d["t"], ref["t"], ref["NHII"] - ref["NHII"][0])
        a.plot(d["t"][ok], ((d["NHII"] - d["NHII"][0]) / rr - 1)[ok] * 100, ls, color=COL[n], lw=2,
               label=f"config {cfg}, rt_nsubcycle = {n} (0.01 c)")
a.axhline(0, color="0.6", lw=0.8)
a.set_xlabel("t [Myr]")
a.set_ylabel("Delta N_HII relative to rt_nsubcycle = 1  [%]")
a.set_title("Stromgren: ionised atoms vs the unsubcycled run", fontsize=10)
a.legend(fontsize=8, frameon=False)
fig.suptitle("Official RAMSES-RT, idealized tests: photon conservation with RT subcycling", fontsize=12)
fig.savefig(png, dpi=110)
print(png)

# radial x_HII profiles at t ~ 100 Myr, 0.01 c (second figure: <png>_prof.png)
import glob  # noqa: E402
import ramses_io as R  # noqa: E402
fig2, ax2 = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
rb = np.linspace(0, 7.5, 31)
rc = 0.5 * (rb[1:] + rb[:-1])
for j, cfg in enumerate("AB"):
    a = ax2[j]
    for n in ("1", "10", "100"):
        run = f"{top}/S{cfg}_c0.01_n{n}"
        if not os.path.isdir(run):
            continue
        outs = sorted(glob.glob(f"{run}/output_*"))
        ts = [R.read_info(o)["time"] for o in outs]
        o = outs[int(np.argmin(np.abs(np.array(ts) - 100)))]
        info = R.read_info(o)
        c = R.read_cells(o, nproc=8)
        x = c[R.hydro_names(o)[int(info["iIons"]) - 1]]
        r = np.sqrt((c["x"] - .5)**2 + (c["y"] - .5)**2 + (c["z"] - .5)**2) * info["boxlen"]
        V = c["dx"]**3
        prof = np.array([np.sum((x * V)[(r >= lo) & (r < hi)]) / np.sum(V[(r >= lo) & (r < hi)]) if np.any((r >= lo) & (r < hi)) else np.nan
                         for lo, hi in zip(rb[:-1], rb[1:])])
        a.plot(rc, prof, color=COL[n], lw=2, label=f"rt_nsubcycle = {n} (t = {info['time']:.0f} Myr)")
    rs = 5.4 * (1 - np.exp(-100 / 122.4))**(1 / 3)
    a.axvline(rs, color="0.5", lw=1, ls="--", label=f"analytic front {rs:.2f} kpc")
    for rr in ((2, 4) if cfg == "A" else ()):
        a.axvspan(0, rr, color="0.9", alpha=0.5, lw=0)
    a.set_xlabel("distance from the source [kpc]")
    a.set_ylabel("volume-averaged x_HII")
    a.set_title("config A: L7 r < 2, L6 r < 4 kpc (shaded)" if cfg == "A" else
                "config B: refined spheres centred 5 kpc away (along x)", fontsize=10)
    a.legend(fontsize=8, frameon=False)
fig2.suptitle("Stromgren test, 0.01 c: ionisation profile at 100 Myr", fontsize=11)
p2 = png.replace(".png", "_prof.png")
fig2.savefig(p2, dpi=110)
print(p2)
