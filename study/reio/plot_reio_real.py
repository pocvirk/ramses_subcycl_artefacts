"""Box B runs with several realizations (star-formation seed iseed = 0, 2, 3: runs B_c*_n*, B_c*_n*_r2, B_c*_n*_r3;
riker 2027-01-01). Median over realizations (line), min-max (shading).
  <out>.png        as plot_reio.py fig 1: x_HII_V, M*, cumulative escaped / emitted (halos), halo f_esc, transport
                   photon creation per interval (% of emitted), cumulative transport creation / cumulative escaped
  <out>_trend.png  c 0.01 -> 0.1 with nsub 1 and 100: ratio (difference for x_HII_V) of the medians (line), and the
                   min-max of the 9 realization pairs (shading)
  <out>.txt        numbers; <out>_table.tex  LaTeX table (medians, [min, max]) at the reference redshifts
usage: python plot_reio_real.py RUNS_DIR DIAG_DIR out.png
"""
import os
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_reio import COL, LS, RUNS, escaped, halos, history, tallies  # noqa: E402  (plot_reio reads argv[1:3])

warnings.simplefilter("ignore", RuntimeWarning)
REAL = ["", "_r2", "_r3"]
ZG = np.linspace(5, 14, 361)
EDGES = np.array([0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.1667])
ZI = 0.5 * (1 / EDGES[:-1] + 1 / EDGES[1:]) - 1
ZS = [9.0, 8.09, 7.33, 6.69, 5.9, 5.0]


def on(zg, z, y):
    z, y = np.asarray(z, float), np.asarray(y, float)
    if len(z) < 2:
        return np.full(len(zg), np.nan)
    o = np.argsort(z)
    v = np.interp(zg, z[o], y[o])
    v[(zg < z.min() - 1e-3) | (zg > z.max() + 1e-3)] = np.nan
    return v


def case(c, n):
    """Per-realization arrays on common grids for one (c, nsub)."""
    out = {"runs": []}
    for k in REAL:
        r = f"B_c{c}_n{n}{k}"
        h = history(r)
        if not h or not os.path.exists(f"{os.environ.get('TOP', sys.argv[1])}/{r}/done"):
            continue
        out["runs"].append(r)
        z = [x["z"] for x in h]
        out.setdefault("x", []).append(on(ZG, z, [x["xHII_V"] for x in h]))
        out.setdefault("ms", []).append(on(ZG, z, [x["Mstar"] for x in h]))
        zf, f = halos(r)
        out.setdefault("zf", zf)
        out.setdefault("fesc", []).append(on(out["zf"], zf, f))
        es = escaped(r)
        ze, ce, cn = es if es is not None else ([], [], [])
        out.setdefault("esc", []).append(on(out["zf"], ze, np.where(np.asarray(cn) > 0, ce / np.maximum(cn, 1e-300), np.nan)))
        d = tallies(r)
        rr = np.full(len(ZI), np.nan); cum = np.full(len(ZS), np.nan); te = np.full(len(out["zf"]), np.nan)
        if d is not None:
            a, E, T = d["a"], d["emit"], d["transp"] + d["reflux"]
            for q, (a0, a1) in enumerate(zip(EDGES[:-1], EDGES[1:])):
                if a1 > a[-1] + 1e-4 or a0 < a[0]:
                    continue
                i0, i1 = np.searchsorted(a, a0), min(np.searchsorted(a, a1), len(a) - 1)
                if E[i1] > E[i0]:
                    rr[q] = (T[i1] - T[i0]) / (E[i1] - E[i0]) * 100
            for q, z in enumerate(ZS):
                ae = 1 / (1 + z)
                if a[0] <= ae <= a[-1] + 1e-4:
                    i = min(np.searchsorted(a, ae), len(a) - 1); cum[q] = T[i] / E[i] * 100
            if es is not None:
                Tz = np.interp(1 / (1 + ze), a, T)
                v = np.where((ce > 0) & (ze < 11.6) & (1 / (1 + ze) >= a[0]), Tz / np.maximum(ce, 1e-300), np.nan)
                te = on(out["zf"], ze, v)
        out.setdefault("tr", []).append(rr); out.setdefault("cum", []).append(cum); out.setdefault("te", []).append(te)
    for k in ("x", "ms", "fesc", "esc", "tr", "cum", "te"):
        if k in out:
            out[k] = np.array(out[k])
    return out


def band(ax, x, Y, ls, col, lab, marker=None):
    m = np.nanmedian(Y, 0)
    ax.plot(x, m, ls, color=col, lw=2, label=lab, marker=marker, ms=3)
    if len(Y) > 1:
        ax.fill_between(x, np.nanmin(Y, 0), np.nanmax(Y, 0), color=col, alpha=0.15 if ls == "-" else 0.10, lw=0)


if __name__ == "__main__":
    png = sys.argv[3]
    D = {(c, n): case(c, n) for c, n in RUNS}
    txt = open(png.replace(".png", ".txt"), "w")
    for (c, n), d in D.items():
        txt.write(f"c={c} nsub={n}: {len(d['runs'])} realizations {d['runs']}\n")

    fig, ax = plt.subplots(2, 3, figsize=(19, 9), constrained_layout=True)
    for (c, n), d in D.items():
        if not d["runs"]:
            continue
        lab = f"c = {c} c, rt_nsubcycle = {n} (N={len(d['runs'])})"
        m = ZG < 14
        band(ax[0, 0], ZG[m], d["x"][:, m], LS[c], COL[n], lab)
        band(ax[0, 1], ZG[m], d["ms"][:, m], LS[c], COL[n], lab)
        band(ax[0, 2], d["zf"], d["esc"], LS[c], COL[n], lab)
        band(ax[1, 0], d["zf"], d["fesc"], LS[c], COL[n], lab, marker="o")
        if np.isfinite(d["tr"]).any():
            band(ax[1, 1], ZI, d["tr"], LS[c], COL[n], lab, marker="o")
        if n != "1" and np.isfinite(d["te"]).any():
            band(ax[1, 2], d["zf"], d["te"], LS[c], COL[n], lab, marker="o")
    ax[0, 0].set_ylabel("volume-weighted x_HII")
    ax[0, 1].set_ylabel("M* [Msun]"); ax[0, 1].set_yscale("log")
    ax[0, 2].set_ylabel("cumulative escaped / cumulative emitted (halos)")
    ax[1, 0].set_ylabel("global f_esc (halos, R200)"); ax[1, 0].set_yscale("log")
    ax[1, 1].set_ylabel("photons created (+) / destroyed (-) by transport\nper interval, % of emitted")
    ax[1, 2].set_ylabel("photons created by transport (cumulative)\n/ photons escaped from halos (cumulative)")
    for a_ in (ax[1, 1], ax[1, 2]):
        a_.axhline(0, color="0.6", lw=0.8)
    for a_ in ax.flat:
        a_.set_xlabel("z"); a_.set_xlim(14, 5); a_.grid(alpha=0.3); a_.legend(fontsize=8, frameon=False)
    fig.suptitle("Box B (4 cMpc/h, 256^3, L8-12), official RAMSES-RT, sf_model 0 + thermal SN: median of the realizations "
                 "(iseed), shading = min-max", fontsize=12)
    fig.savefig(png, dpi=110)

    # c trend
    fig2, ax2 = plt.subplots(1, 4, figsize=(21, 4.8), constrained_layout=True)
    for n in ("1", "100"):
        d1, d2 = D[("0.01", n)], D[("0.1", n)]
        if not (d1["runs"] and d2["runs"]):
            continue
        lab = f"rt_nsubcycle = {n} ({len(d2['runs'])} x {len(d1['runs'])} realizations)"
        zf = d1["zf"]
        f2 = np.array([on(zf, d2["zf"], y) for y in d2["fesc"]]); e2 = np.array([on(zf, d2["zf"], y) for y in d2["esc"]])
        for j, (k, x, Y1, Y2, diff) in enumerate([("M*", ZG, d1["ms"], d2["ms"], False), ("x_HII_V", ZG, d1["x"], d2["x"], True),
                                                   ("f_esc", zf, d1["fesc"], f2, False), ("escaped/emitted", zf, d1["esc"], e2, False)]):
            med = np.nanmedian(Y2, 0) - np.nanmedian(Y1, 0) if diff else np.nanmedian(Y2, 0) / np.nanmedian(Y1, 0)
            P = np.array([(y2 - y1) if diff else (y2 / y1) for y2 in Y2 for y1 in Y1])
            m = (x >= 5) & (x <= 12)
            ax2[j].plot(x[m], med[m], "-", color=COL[n], lw=2, marker="o" if x is zf else None, ms=3, label=lab)
            if len(P) > 1:
                ax2[j].fill_between(x[m], np.nanmin(P, 0)[m], np.nanmax(P, 0)[m], color=COL[n], alpha=0.15, lw=0)
            if k == "f_esc":
                s = np.isfinite(med) & (zf <= 12.05)
                txt.write(f"nsub={n}: f_esc ratio of medians (0.1c/0.01c) > 1 in {int(np.sum(med[s] > 1))}/{int(s.sum())} snapshots "
                          f"(z<=12), median ratio {np.nanmedian(med[s]):.3f}; all 9 pairs > 1: {int(np.sum(np.nanmin(P, 0)[s] > 1))}, "
                          f"all < 1: {int(np.sum(np.nanmax(P, 0)[s] < 1))}\n")
            if k == "escaped/emitted":
                for z in ZS:
                    i = int(np.argmin(np.abs(zf - z)))
                    txt.write(f"nsub={n}: cumulative escaped fraction ratio at z={zf[i]:.2f}: median {med[i]:.3f} "
                              f"[pairs {np.nanmin(P, 0)[i]:.3f}, {np.nanmax(P, 0)[i]:.3f}]\n")
            if k == "M*":
                for z in ZS:
                    i = int(np.argmin(np.abs(ZG - z)))
                    txt.write(f"nsub={n}: M* ratio at z={z}: median {med[i]:.3f} [pairs {np.nanmin(P, 0)[i]:.3f}, {np.nanmax(P, 0)[i]:.3f}]\n")
    for a_, y0, yl in zip(ax2, (1, 0, 1, 1), ("M*(0.1 c) / M*(0.01 c)", "x_HII_V(0.1 c) - x_HII_V(0.01 c)",
                                             "halo f_esc(0.1 c) / f_esc(0.01 c)", "cumulative escaped fraction (0.1 c) / (0.01 c)")):
        a_.axhline(y0, color="0.6", lw=0.8); a_.set_xlabel("z"); a_.set_xlim(12, 5); a_.grid(alpha=0.3); a_.set_ylabel(yl)
        a_.legend(fontsize=8, frameon=False)
    fig2.suptitle("Effect of the reduced speed of light, with and without RT subcycling: ratio of the medians, "
                  "shading = min-max over all realization pairs", fontsize=12)
    fig2.savefig(png.replace(".png", "_trend.png"), dpi=110)

    # table
    def cell(Y, zg, z, fmt):
        i = int(np.argmin(np.abs(zg - z)))
        v = Y[:, i]
        if not np.isfinite(v).any():
            return "--"
        s = fmt.format(np.nanmedian(v))
        return s + (r"{\tiny\,[" + fmt.format(np.nanmin(v)) + "," + fmt.format(np.nanmax(v)) + "]}" if len(v) > 1 else "")

    tab = [r"\begin{tabular}{ll" + "r" * len(ZS) + "}", r"\toprule",
           r"run & & " + " & ".join(f"$z={z:g}$" for z in ZS) + r" \\", r"\midrule"]
    for (c, n), d in D.items():
        if not d["runs"]:
            continue
        tab.append(f"$c={c}$, nsub={n} (N={len(d['runs'])})" + r" & $x_{\rm HII,V}$ & " + " & ".join(cell(d["x"], ZG, z, "{:.3f}") for z in ZS) + r" \\")
        tab.append(r" & $M_\star$ [$10^9\,M_\odot$] & " + " & ".join(cell(d["ms"] / 1e9, ZG, z, "{:.2f}") for z in ZS) + r" \\")
        tab.append(r" & $f_{\rm esc}$ & " + " & ".join(cell(d["fesc"], d["zf"], z, "{:.3f}") for z in ZS) + r" \\")
        tab.append(r" & éch./émis (cumul) & " + " & ".join(cell(d["esc"], d["zf"], z, "{:.3f}") for z in ZS) + r" \\")
        cum = d["cum"]
        tab.append(r" & transport/émis (cumul, \%) & " + " & ".join(cell(cum, np.array(ZS), z, "{:+.2f}") for z in ZS) + r" \\")
        tab.append(r"\midrule")
    tab[-1] = r"\bottomrule"
    tab.append(r"\end{tabular}")
    open(png.replace(".png", "_table.tex"), "w").write("\n".join(tab) + "\n")
    txt.close()
    print(png, png.replace(".png", "_trend.png"), png.replace(".png", "_table.tex"), png.replace(".png", ".txt"))
