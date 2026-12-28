"""Minimal reader for RAMSES(-RT) outputs: leaf cells of amr/hydro/rt_NNNNN.outXXXXX (riker 2026-12-28).

Standalone (numpy only).  Assumes hilbert ordering and no boundary grids (periodic / cosmological boxes).
  info = read_info(outdir)               -> dict of the info_NNNNN.txt and info_rt_NNNNN.txt scalars (+ 'rt_c_frac' list)
  c    = read_cells(outdir, nproc=8)     -> dict of numpy arrays over leaf cells:
           level (1 = root cell), x, y, z (box units, cell centres), dx (box units),
           every hydro and rt variable under its descriptor name (code units, as written).
RT output convention (rt/rt_output_hydro.f90): 'photon_flux_NN' = rt_c(level) * Np  (code units), so
  Np [code] = photon_flux_NN / rt_c(level),  rt_c = rt_c_frac(level) * c_cgs / unit_v,  unit_v = unit_l / unit_t,
  photons in a cell = Np * unit_np * (dx * boxlen * unit_l)**3.
"""
import glob
import os
import re
from multiprocessing import get_context

Pool = get_context("fork").Pool            # python >= 3.14 defaults to forkserver; fork keeps scripts without a main guard working

import numpy as np

C_CGS = 2.99792458e10


def _records(path):
    """All Fortran sequential records of a file as uint8 views."""
    b = np.fromfile(path, dtype=np.uint8)
    out, i = [], 0
    while i < len(b):
        n = int(b[i:i + 4].view(np.int32)[0])
        out.append(b[i + 4:i + 4 + n])
        i += n + 8
    return out


def _descriptor(path):
    names = []
    for line in open(path):
        if not line.startswith("#"):
            names.append(line.split(",")[1].strip())
    return names


def _nout(outdir):
    return int(os.path.basename(os.path.normpath(outdir)).split("_")[-1])


def hydro_names(outdir):
    return _descriptor(f"{outdir}/hydro_file_descriptor.txt")


def read_info(outdir):
    n = _nout(outdir)
    info = {}
    for fn in (f"{outdir}/info_{n:05d}.txt", f"{outdir}/info_rt_{n:05d}.txt"):
        if not os.path.exists(fn):
            continue
        for line in open(fn):
            m = re.match(r"\s*([A-Za-z_][\w ]*?)\s*=\s*(.+)$", line)
            if not m:
                continue
            key, val = m.group(1).strip(), m.group(2).split()
            try:
                v = [float(s) for s in val]
            except ValueError:
                continue
            info[key] = v if key == "rt_c_frac" else v[0]
    return info


def _cpu(args):
    outdir, n, icpu, hnames, rnames = args
    amr = _records(f"{outdir}/amr_{n:05d}.out{icpu:05d}")
    ncpu = int(amr[0].view(np.int32)[0])
    nlmax = int(amr[3].view(np.int32)[0])
    assert int(amr[5].view(np.int32)[0]) == 0, "boundary grids not supported"
    numbl = amr[21].view(np.int32).reshape(nlmax, ncpu)          # numbl(icpu, ilevel), Fortran order
    assert amr[24].tobytes().decode().strip().startswith("hilbert")
    ia = 29                                                       # first grid record (after ordering, bound_key, coarse son/flag/cpu_map)
    files = {}
    if hnames:
        files["h"] = (_records(f"{outdir}/hydro_{n:05d}.out{icpu:05d}"), hnames)
    if rnames:
        files["r"] = (_records(f"{outdir}/rt_{n:05d}.out{icpu:05d}"), rnames)
    pos = {k: 6 for k in files}                                   # 6 header records in hydro and rt files
    corner = np.array([[(i & 1), (i >> 1) & 1, (i >> 2) & 1] for i in range(8)], float) - 0.5
    out = {k: [] for k in ["level", "x", "y", "z", "dx"] + hnames + rnames}
    for il in range(nlmax):
        dx = 0.5**(il + 1)
        for jcpu in range(ncpu):
            ng = int(numbl[il, jcpu])
            for k in files:
                pos[k] += 2                                       # ilevel, ncache
            if ng == 0:
                continue
            xg = np.stack([amr[ia + 3 + q].view(np.float64) for q in range(3)], 1)
            son = np.stack([amr[ia + 13 + q].view(np.int32) for q in range(8)], 1)
            ia += 37                                              # ind, next, prev, xg(3), father, nbor(6), son(8), cpu_map(8), flag1(8)
            mine = jcpu == icpu - 1
            vals = {}
            for k, (rec, names) in files.items():
                if mine:
                    vals[k] = [[rec[pos[k] + ic * len(names) + q].view(np.float64) for q in range(len(names))] for ic in range(8)]
                pos[k] += 8 * len(names)
            if not mine:
                continue
            for ic in range(8):
                leaf = (son[:, ic] == 0) | (il == nlmax - 1)
                if not leaf.any():
                    continue
                p = xg[leaf] + corner[ic] * dx
                m = int(leaf.sum())
                out["level"].append(np.full(m, il + 1, np.int16))
                out["dx"].append(np.full(m, dx))
                for q, a in enumerate("xyz"):
                    out[a].append(p[:, q])
                for k, (rec, names) in files.items():
                    for q, v in enumerate(names):
                        out[v].append(vals[k][ic][q][leaf])
    return {k: (np.concatenate(v) if v else np.zeros(0)) for k, v in out.items()}


def read_cells(outdir, nproc=8, hydro=True, rt=True):
    n = _nout(outdir)
    hnames = _descriptor(f"{outdir}/hydro_file_descriptor.txt") if hydro else []
    rfn = f"{outdir}/rt_file_descriptor.txt"
    rnames = _descriptor(rfn) if rt and os.path.exists(rfn) else []
    ncpu = len(glob.glob(f"{outdir}/amr_{n:05d}.out*"))
    args = [(outdir, n, k, hnames, rnames) for k in range(1, ncpu + 1)]
    if nproc > 1:
        with Pool(min(nproc, ncpu)) as p:
            parts = p.map(_cpu, args)
    else:
        parts = [_cpu(a) for a in args]
    return {k: np.concatenate([q[k] for q in parts]) for k in parts[0]}


def photons(c, info, group=1):
    """Number of photons of a group in each leaf cell."""
    unit_l, unit_t = info["unit_l"], info["unit_t"]
    frac = np.asarray(info["rt_c_frac"])                          # per level, from levelmin
    lmin = int(info["levelmin"])
    f = frac[np.clip(c["level"] - lmin, 0, len(frac) - 1)]
    rt_c = f * C_CGS / (unit_l / unit_t)
    Np = c[f"photon_flux_{group:02d}"] / rt_c
    vol = (c["dx"] * info["boxlen"] * unit_l)**3
    return Np * info["unit_np"] * vol


_PTYPES = {"d": np.float64, "i": np.int32, "b": np.int8, "q": np.int64, "f": np.float32}


def _cpu_part(args):
    path, names, types = args
    rec = _records(path)[-len(names):]                            # header records first, then one record per field
    return {v: rec[q].view(_PTYPES[t]).copy() for q, (v, t) in enumerate(zip(names, types))}


def read_particles(outdir, nproc=8):
    """All particles (every field of part_file_descriptor.txt); family 1 = DM, 2 = stars."""
    n = _nout(outdir)
    names, types = [], []
    for line in open(f"{outdir}/part_file_descriptor.txt"):
        if not line.startswith("#"):
            s = [w.strip() for w in line.split(",")]
            names.append(s[1]); types.append(s[2])
    files = sorted(glob.glob(f"{outdir}/part_{n:05d}.out*"))
    args = [(f, names, types) for f in files]
    if nproc > 1:
        with Pool(min(nproc, len(files))) as p:
            parts = p.map(_cpu_part, args)
    else:
        parts = [_cpu_part(a) for a in args]
    return {v: np.concatenate([q[v] for q in parts]) for v in names}
