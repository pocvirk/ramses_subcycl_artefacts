"""f_esc versus stellar age in halo mass bins, from fesc_age_ramses.py outputs (riker 2026-12-31).
Each curve is a GROUP of runs (realizations): the photon-weighted ray-traced f_esc (R200) per (age bin, halo mass bin) is
computed for each realization, then the median is drawn and the min-max range shaded.
  row 1: f_esc(age) per halo mass bin (colour) and group (line style)
  row 2: share of the intrinsic ionizing photons per age bin
  row 3: ratio of the medians, second group / first group
usage: python fesc_age_plot.py NPZ_DIR OUT_PREFIX "label:linestyle:run1+run2+run3" "label:linestyle:run..." [...]
       (npz files NPZ_DIR/<run>_a<A>.npz; scale factors from env FESC_AS, default 0.1,0.12,0.145,0.1667;
        optional title prefix from env FESC_TITLE)
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402
import numpy as np  # noqa: E402

D, out = sys.argv[1], sys.argv[2]
GROUPS = [tuple(x.split(":", 2)) for x in sys.argv[3:]]
AS = os.environ.get("FESC_AS", "0.1,0.12,0.145,0.1667").split(",")
AGE = np.array([0, 1, 2, 3, 5, 7, 10, 15, 20, 30, 50])
ac = np.sqrt(np.maximum(AGE[1:], 0.5) * np.maximum(AGE[:-1], 0.5))
MB = [(7.0, 8.5, "#257de0", "log Mh 7-8.5"), (8.5, 9.5, "#00b894", "log Mh 8.5-9.5"), (9.5, 11.0, "#f47230", "log Mh 9.5-11"),
      (0.0, 99.0, "0.2", "all halos")]


def curves(f):
    g = np.load(f, allow_pickle=True)
    age, nd, fs, hmh = g["age"], g["ndot"], g["fesc_star"], g["host_mh"]
    ok = np.isfinite(fs) & (nd > 0)
    lm = np.log10(np.where(np.isfinite(hmh), hmh, 1.0))
    tot = nd[ok].sum()
    fe = np.full((len(MB), len(ac)), np.nan); sh = np.full((len(MB), len(ac)), np.nan)
    for i, (lo, hi, _, _) in enumerate(MB):
        mm = ok & (lm >= lo) & (lm < hi)
        for j, (a0, a9) in enumerate(zip(AGE[:-1], AGE[1:])):
            s = mm & (age >= a0) & (age < a9)
            if s.sum() >= 3 and nd[s].sum() > 0:
                fe[i, j] = np.sum(fs[s] * nd[s]) / nd[s].sum()
            sh[i, j] = nd[s].sum() / tot
    glob_f = np.sum(fs[ok] * nd[ok]) / tot
    return fe, sh, glob_f, float(g["z"])


res = {}
for lab, ls, runs in GROUPS:
    for A in AS:
        cs = [curves(f"{D}/{r}_a{A}.npz") for r in runs.split("+") if os.path.exists(f"{D}/{r}_a{A}.npz")]
        if cs:
            res[(lab, A)] = cs
AS = [A for A in AS if all((lab, A) in res for lab, _, _ in GROUPS)]
txt = open(out + ".txt", "w")
fig, ax = plt.subplots(3, len(AS), figsize=(4.6 * len(AS), 11), squeeze=False, sharex=True,
                       gridspec_kw=dict(height_ratios=[1.6, 0.9, 1.0]))
for j, A in enumerate(AS):
    med = {}
    for lab, ls, runs in GROUPS:
        cs = res[(lab, A)]
        fe = np.array([c[0] for c in cs]); sh = np.array([c[1] for c in cs])
        with np.errstate(all="ignore"):
            import warnings
            warnings.simplefilter("ignore", RuntimeWarning)
            m = np.nanmedian(fe, 0); lo_, hi_ = np.nanmin(fe, 0), np.nanmax(fe, 0)
        med[lab] = m
        z = cs[0][3]
        txt.write(f"== {lab} z={z:.2f} ({len(cs)} realizations): global photon-weighted fesc " +
                  " ".join(f"{c[2]:.4f}" for c in cs) + f", median {np.median([c[2] for c in cs]):.4f}\n")
        for i, (_, _, col, name) in enumerate(MB):
            lw = 2.4 if name == "all halos" else 1.6
            ax[0, j].plot(ac, m[i], ls, color=col, lw=lw, marker="o", ms=3, label=f"{name}, {lab}")
            if len(cs) > 1:
                ax[0, j].fill_between(ac, lo_[i], hi_[i], color=col, alpha=0.12, lw=0)
            ax[1, j].plot(ac, np.nanmedian(sh, 0)[i], ls, color=col, lw=lw)
            txt.write(f"  {name}: median fesc per age bin " + " ".join(f"[{a0}-{a9}] {v:.3f}" for a0, a9, v in zip(AGE[:-1], AGE[1:], m[i])) + "\n")
    if len(GROUPS) >= 2:
        l1, l2 = GROUPS[0][0], GROUPS[1][0]
        for i, (_, _, col, name) in enumerate(MB):
            ax[2, j].plot(ac, med[l2][i] / med[l1][i], "-", color=col, lw=2.4 if name == "all halos" else 1.6, marker="o", ms=3, label=name)
        ax[2, j].axhline(1, color="0.6", lw=0.8)
        ax[2, j].set_ylabel(f"f_esc ratio: {l2} / {l1}")
        ax[2, j].set_yscale("log"); ax[2, j].set_ylim(0.2, 5)
        ax[2, j].yaxis.set_major_locator(FixedLocator([0.25, 0.5, 1, 2, 4])); ax[2, j].yaxis.set_minor_locator(NullLocator())
        ax[2, j].set_yticklabels(["0.25", "0.5", "1", "2", "4"])
    ax[0, j].set_yscale("log"); ax[0, j].set_ylim(1e-3, 1.1); ax[0, j].set_title(f"z = {1 / float(A) - 1:.2f}", fontsize=11)
    ax[0, j].set_ylabel("photon-weighted f_esc (ray-traced, R200)")
    ax[1, j].set_yscale("log"); ax[1, j].set_ylim(1e-4, 1); ax[1, j].set_ylabel("share of intrinsic ionizing photons")
    ax[2, j].set_xlabel("stellar age [Myr]")
    for a_ in ax[:, j]:
        a_.set_xscale("log"); a_.set_xlim(0.6, 45); a_.grid(alpha=0.3)
h_, l_ = ax[0, 0].get_legend_handles_labels()
fig.legend(h_, l_, loc="lower center", ncol=len(GROUPS) * 2, fontsize=8.5, frameon=False)
nr = max(len(r.split("+")) for _, _, r in GROUPS)
fig.suptitle(os.environ.get("FESC_TITLE", "") + "f_esc vs stellar age by halo mass: " + " vs ".join(f"{lab} ({ls})" for lab, ls, _ in GROUPS) +
             (f"; median of {nr} realizations, shading = min-max" if nr > 1 else "; 1 realization"), fontsize=11)
fig.tight_layout(rect=(0, 0.06, 1, 0.97))
fig.savefig(out + "_age.png", dpi=110)
print("wrote", out + "_age.png", out + ".txt")
