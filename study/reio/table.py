"""LaTeX table of the box B runs at selected redshifts (riker 2026-12-29): x_HII_V, M*, global halo f_esc, cumulative
transport photon creation (rtcd, % of emitted).  usage: python table.py RUNS_DIR DIAG_DIR > table.tex"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_reio import RUNS, halos, history, tallies  # noqa: E402  (plot_reio reads argv[1:3] at import)

ZS = [9.0, 8.09, 7.33, 6.69, 5.9, 5.0]


def val(h, k, z):
    zz = np.array([x["z"] for x in h]); i = int(np.argmin(np.abs(zz - z)))
    return h[i][k]


print(r"\begin{tabular}{ll" + "r" * len(ZS) + "}")
print(r"\toprule")
print(r"run & & " + " & ".join(f"$z={z:g}$" for z in ZS) + r" \\")
print(r"\midrule")
for c, n in RUNS:
    r = f"B_c{c}_n{n}"
    h = history(r)
    if h is None:
        continue
    zf, f = halos(r)
    d = tallies(r)
    name = f"$c={c}$, nsub={n}"
    print(name + r" & $x_{\rm HII,V}$ & " + " & ".join(f"{val(h, 'xHII_V', z):.3f}" for z in ZS) + r" \\")
    print(r" & $M_\star$ [$10^9\,M_\odot$] & " + " & ".join(f"{val(h, 'Mstar', z) / 1e9:.3f}" for z in ZS) + r" \\")
    if len(zf):
        print(r" & $f_{\rm esc}$ & " + " & ".join(f"{f[int(np.argmin(np.abs(zf - z)))]:.3f}" for z in ZS) + r" \\")
    if d is not None:
        a, E, T = d["a"], d["emit"], d["transp"] + d["reflux"]
        cells = []
        for z in ZS:
            ae = 1 / (1 + z)
            if ae > a[-1] + 1e-4 or ae < a[0]:
                cells.append("--")
                continue
            i = min(np.searchsorted(a, ae), len(a) - 1)
            cells.append(f"{T[i] / E[i] * 100:+.2f}\\%")
        print(r" & transport/émis (cumul) & " + " & ".join(cells) + r" \\")
    print(r"\midrule")
print(r"\bottomrule")
print(r"\end{tabular}")
