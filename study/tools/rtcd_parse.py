"""Parse rt_cons_diag ("rtcd") lines of a RAMSES run.log (diagnostic build study/patch/rtdiag).
Each rtcd: line (once per coarse step) holds cumulative photon tallies since the (re)start:
  emit (star injection), transp (transport, own-level leaf cells), reflux (transport into coarser leaf cells, rt_nsubcycle=1),
  chem (chemistry incl. recombination emission), floor (Np floor / flux limiter), src (namelist sources), Ntot (all leaf photons now).
'rtcd L' lines: per level, the same 6 tallies (emit, transp, reflux, chem, floor, src).
Time / a: taken from the last 'Fine step' line before each rtcd line.
usage (module): d = parse(path) -> dict of numpy arrays: t, a, Ntot, emit, transp, reflux, chem, floor, src, lev (nstep, nlev, 6), levels
"""
import re, numpy as np

FS = re.compile(r"Fine step=\s*(\d+)\s+t=\s*(\S+)\s+dt=\s*\S+\s+a=\s*(\S+)")
SUM = re.compile(r"rtcd: a=\s*(\S+) Ntot=\s*(\S+) emit=\s*(\S+) transp=\s*(\S+) reflux=\s*(\S+) chem=\s*(\S+) floor=\s*(\S+) src=\s*(\S+)")
LEV = re.compile(r"rtcd L\s*(\d+)\s+(.*)")


def parse(path):
    t = a = 0.0
    rows, levrows, cur = [], [], {}
    with open(path, errors="replace") as f:
        for l in f:
            if "Fine step" in l:
                m = FS.search(l)
                if m:
                    t, a = float(m.group(2)), float(m.group(3))
            elif l.startswith(" rtcd:"):
                m = SUM.search(l)
                if m:
                    if cur:
                        levrows.append(cur)
                    cur = {}
                    v = [float(x) for x in m.groups()]
                    rows.append([t, a] + v[1:])
            elif l.startswith(" rtcd L"):
                m = LEV.search(l)
                if m:
                    cur[int(m.group(1))] = [float(x) for x in m.group(2).split()]
    if cur:
        levrows.append(cur)
    r = np.array(rows)
    out = {k: r[:, i] for i, k in enumerate(["t", "a", "Ntot", "emit", "transp", "reflux", "chem", "floor", "src"])} if len(r) else {}
    if levrows:
        levels = sorted(levrows[0])
        out["levels"] = np.array(levels)
        out["lev"] = np.array([[lr.get(L, [np.nan] * 6) for L in levels] for lr in levrows[:len(r)]])
    return out
