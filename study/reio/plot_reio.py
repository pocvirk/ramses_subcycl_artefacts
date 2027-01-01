"""Figures of the box B reionization runs (official RAMSES-RT, riker 2026-12-29).
Reads <run>/history/history.json (history.py), <run>/dashboard/halos_iter*.txt (halo f_esc) and, when available,
the rtcd photon tallies of the diagnostic (bit-identical) build.
  fig 1 (<out>.png): x_HII_V(z), M*(z), global f_esc(z) = sum Ndot f_esc / sum Ndot over halos, transport photon
                     creation per interval / emitted (rtcd)
  fig 2 (<out>_trend.png): c 0.01 -> 0.1 ratios of M* and f_esc, for nsub 1 and nsub 100
usage: python plot_reio.py RUNS_DIR DIAG_DIR out.png
"""
import glob
import json
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools"))
from rtcd_parse import parse, stitch  # noqa: E402

top, dtop = sys.argv[1], sys.argv[2]
COL = {"1": "#257de0", "100": "#f47230"}
LS = {"0.01": "--", "0.1": "-"}
RUNS = [(c, n) for c in ("0.01", "0.1") for n in ("1", "100")]


def history(r):
    f = f"{top}/{r}/history/history.json"
    return json.load(open(f)) if os.path.exists(f) else None


def halos(r):
    z, f = [], []
    for fn in glob.glob(f"{top}/{r}/dashboard/halos_iter*.txt"):
        zz = float(re.search(r"z=([\d.]+)", open(fn).readline()).group(1))
        h = np.loadtxt(fn, ndmin=2)
        if len(h) == 0:
            continue
        N, fe = h[:, 9], h[:, -1]
        ok = np.isfinite(fe) & (N > 0)
        z.append(zz); f.append(np.sum(N[ok] * fe[ok]) / N[ok].sum())
    o = np.argsort(z)
    return np.array(z)[o], np.array(f)[o]


def escaped(r):
    """z (decreasing), cumulative photons escaping halos (int sum Ndot f_esc dt) and emitted by halo stars, from z of the first dashboard."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from history import t_phys
    z, e, n = [], [], []
    for fn in glob.glob(f"{top}/{r}/dashboard/halos_iter*.txt"):
        zz = float(re.search(r"z=([\d.]+)", open(fn).readline()).group(1))
        h = np.loadtxt(fn, ndmin=2)
        if len(h) == 0:
            continue
        N, fe = h[:, 9], h[:, -1]
        ok = np.isfinite(fe) & (N > 0)
        z.append(zz); e.append(np.sum(N[ok] * fe[ok])); n.append(N.sum())
    if not z:
        return None
    o = np.argsort(z)[::-1]
    z, e, n = np.array(z)[o], np.array(e)[o], np.array(n)[o]
    t = t_phys(1 / (1 + z), 0.3175, 0.6825, 67.11) * 3.15576e13
    ce = np.concatenate([[0], np.cumsum(0.5 * (e[1:] + e[:-1]) * np.diff(t))])
    cn = np.concatenate([[0], np.cumsum(0.5 * (n[1:] + n[:-1]) * np.diff(t))])
    return z, ce, cn


def tallies(r):
    for cand in (f"{dtop}/{r}_full/run.log", f"{top}/{r}/run.log"):
        if os.path.exists(cand):
            d = stitch(parse(cand))
            if d and len(d.get("a", [])) > 10:
                return d
    return None


if __name__ == "__main__":
    png = sys.argv[3]
    fig, ax = plt.subplots(2, 3, figsize=(19, 9), constrained_layout=True)
    for c, n in RUNS:
        r = f"B_c{c}_n{n}"
        h = history(r)
        lab = f"c = {c} c, rt_nsubcycle = {n}"
        if h:
            z = np.array([x["z"] for x in h]); m = z < 14
            ax[0, 0].plot(z[m], [x["xHII_V"] for x, k in zip(h, m) if k], LS[c], color=COL[n], lw=2, label=lab)
            ax[0, 1].plot(z[m], [x["Mstar"] for x, k in zip(h, m) if k], LS[c], color=COL[n], lw=2, label=lab)
        zf, f = halos(r)
        if len(zf):
            ax[1, 0].plot(zf, f, LS[c], color=COL[n], lw=2, marker="o", ms=3, label=lab)
        d = tallies(r)
        if d is not None:
            a, E, T = d["a"], d["emit"], d["transp"] + d["reflux"]
            edges = np.array([0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.1667])
            zz, rr = [], []
            for a0, a1 in zip(edges[:-1], edges[1:]):
                if a1 > a[-1] + 1e-4 or a0 < a[0]:
                    continue
                i0, i1 = np.searchsorted(a, a0), min(np.searchsorted(a, a1), len(a) - 1)
                if E[i1] > E[i0]:
                    zz.append(0.5 * (1 / a0 + 1 / a1) - 1); rr.append((T[i1] - T[i0]) / (E[i1] - E[i0]) * 100)
            ax[1, 1].plot(zz, rr, LS[c], color=COL[n], lw=2, marker="o", ms=4, label=lab)
            es = escaped(r)
            if es is not None and n != "1":
                ze, ce, cn = es
                Tz = np.interp(1 / (1 + ze), a, T)
                ok = (ce > 0) & (ze < 11.6)          # escaped photons are only counted from the first dashboard snapshot
                ax[1, 2].plot(ze[ok], Tz[ok] / ce[ok], LS[c], color=COL[n], lw=2, marker="o", ms=3, label=lab)
        es = escaped(r)
        if es is not None:
            ze, ce, cn = es
            ok = cn > 0
            ax[0, 2].plot(ze[ok], ce[ok] / cn[ok], LS[c], color=COL[n], lw=2, label=lab)
    ax[0, 0].set_ylabel("volume-weighted x_HII")
    ax[0, 1].set_ylabel("M* [Msun]"); ax[0, 1].set_yscale("log")
    ax[1, 0].set_ylabel("global f_esc (halos, R200)"); ax[1, 0].set_yscale("log")
    ax[1, 1].set_ylabel("photons created (+) / destroyed (-) by transport\nper interval, % of emitted")
    ax[1, 1].axhline(0, color="0.6", lw=0.8)
    ax[0, 2].set_ylabel("cumulative escaped / cumulative emitted (halos)")
    ax[1, 2].set_ylabel("photons created by transport (cumulative)\n/ photons escaped from halos (cumulative)")
    ax[1, 2].axhline(0, color="0.6", lw=0.8)
    for a_ in ax.flat:
        a_.set_xlabel("z"); a_.set_xlim(14, 5); a_.grid(alpha=0.3); a_.legend(fontsize=8, frameon=False)
    fig.suptitle("Box B (4 cMpc/h, 256^3, L8-12), official RAMSES-RT, sf_model 0 + thermal SN", fontsize=12)
    fig.savefig(png, dpi=110)
    print(png)

    # c trend
    fig2, ax2 = plt.subplots(1, 3, figsize=(16, 4.6), constrained_layout=True)
    zg = np.linspace(5, 10, 51)
    for n in ("1", "100"):
        h1, h2 = history(f"B_c0.01_n{n}"), history(f"B_c0.1_n{n}")
        if not (h1 and h2):
            continue
        g = lambda h, k: np.interp(zg, [x["z"] for x in h][::-1], [x[k] for x in h][::-1])
        ax2[0].plot(zg, g(h2, "Mstar") / g(h1, "Mstar"), color=COL[n], lw=2, label=f"rt_nsubcycle = {n}")
        ax2[1].plot(zg, g(h2, "xHII_V") - g(h1, "xHII_V"), color=COL[n], lw=2, label=f"rt_nsubcycle = {n}")
        z1, f1 = halos(f"B_c0.01_n{n}"); z2, f2 = halos(f"B_c0.1_n{n}")
        if len(z1) and len(z2):
            ax2[2].plot(zg, np.interp(zg, z2, f2) / np.interp(zg, z1, f1), color=COL[n], lw=2, label=f"rt_nsubcycle = {n}")
    ax2[0].set_ylabel("M*(0.1 c) / M*(0.01 c)")
    ax2[1].set_ylabel("x_HII_V(0.1 c) - x_HII_V(0.01 c)")
    ax2[2].set_ylabel("f_esc(0.1 c) / f_esc(0.01 c)")
    for a_, y0 in zip(ax2, (1, 0, 1)):
        a_.axhline(y0, color="0.6", lw=0.8); a_.set_xlabel("z"); a_.set_xlim(10, 5); a_.grid(alpha=0.3)
        a_.legend(fontsize=8, frameon=False)
    fig2.suptitle("Effect of the reduced speed of light, with and without RT subcycling", fontsize=12)
    p2 = png.replace(".png", "_trend.png")
    fig2.savefig(p2, dpi=110)
    print(p2)
