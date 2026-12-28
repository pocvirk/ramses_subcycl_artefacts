"""2026-11-26: copy of make_sed.py for the REDS fiducial (SSP BPASS M_max 300 pseudo-f1, Z = 0.001). RAMSES-RT SED directory reproducing dyablo's stellar emission: a 5e4 K black-body shape (dyablo temp_black_body),
normalised at every age so that the >13.6 eV photon rate equals the BPASS Q(age) [photons/s/Msun_init] of the dyablo
emissivity table at Z = 0.001 (log-Z interpolation as ParticleUpdate_NGP_src_bpass), emission switched off after
emissivity_tmax = 200 Myr. Single metallicity bin. Output: sed_bpass_bb5e4/{all_seds,age_bins,metallicity_bins}.dat"""
import numpy as np, sys
EMI = "/lustre/orion/ast031/proj-shared/pocvirk/CoDaIII/prod_sr/pocvirk/dyablo/28102026/REDS_src_files/SSP_BPASSv2.2.1_kroupa_binary_MMax300_pseudo-f1_pf_width200Angstrom_emissivites_mags_betas.txt"
ZQ, TBB, TMAX, OUT = 0.001, 5e4, 200.0, "sed_ssp300_bb5e4"
H, C, KB, LSUN = 6.6260702e-27, 2.9979246e10, 1.380649e-16, 3.828e33       # RAMSES constants.f90

rows = [l for l in open(EMI) if l.strip() and not l.lstrip().startswith("#")]
na, nz = int(rows[0]), int(rows[1])
ages = np.array(rows[2].split(","), float)                                  # Myr
zs = np.array(rows[3].split(","), float)
lq = np.log10(np.maximum(np.array([r.split(",") for r in rows[4:4 + nz]], float), 1e-30))
o = np.argsort(zs)
lz = np.clip(np.log10(ZQ), np.log10(zs[o[0]]), np.log10(zs[o[-1]]))
Q = 10**np.array([np.interp(lz, np.log10(zs[o]), lq[o, i]) for i in range(na)])
# dyablo: Q(age) = 10^interp(log age) between table ages, 0 beyond emissivity_tmax
off = ages > TMAX
if not off.any():
    ages = np.append(ages, TMAX * 1.0001); Q = np.append(Q, 0.0); off = ages > TMAX
Q = np.where(off, Q[~off][-1] * 1e-12, Q)                                    # ~0 (RAMSES rebins in log)
ages_yr = ages * 1e6
if ages_yr[0] > 0:
    ages_yr = np.insert(ages_yr, 0, 0.0); Q = np.insert(Q, 0, Q[0])

lam = np.geomspace(10.0, 1e5, 4000)                                         # Angstrom
b = lam**-5 / np.expm1(H * C / (lam * 1e-8 * KB * TBB))                     # B_lambda shape
ion = lam <= 1e8 * H * C / (13.6 * 1.602176634e-12)
nphot = 1e-8 / (H * C) * LSUN * np.trapz((b * lam)[ion], lam[ion])          # photons/s per unit shape (RAMSES fLambda)
seds = Q[:, None] * b[None, :] / nphot                                       # Lsun/A/Msun

with open(f"{OUT}/metallicity_bins.dat", "w") as f:
    f.write(f"{1:8d}\n{ZQ:14.6e}\n")
with open(f"{OUT}/age_bins.dat", "w") as f:
    f.write(f"{len(ages_yr):8d}\n" + "".join(f"{a:14.6e}\n" for a in ages_yr))
def rec(f, a):                                                               # Fortran sequential record
    m = np.array([a.nbytes], np.int32); f.write(m.tobytes() + a.tobytes() + m.tobytes())
with open(f"{OUT}/all_seds.dat", "wb") as f:
    rec(f, np.array([len(lam), len(ages_yr)], np.int32))
    rec(f, lam.astype(np.float64))
    for s in seds:
        rec(f, s.astype(np.float64))
print(f"{len(ages_yr)} ages {ages_yr[1]:.3g}-{ages_yr[-1]:.3g} yr; Q(1 Myr) = {np.interp(1e6, ages_yr, Q):.3e}, "
      f"Q(10 Myr) = {np.interp(1e7, ages_yr, Q):.3e} photons/s/Msun")
