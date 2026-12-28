"""Namelists of the box B reionization runs with official RAMSES-RT (riker 2026-12-28).

Box B: 4 cMpc/h, 256^3 dark matter + gas (MUSIC grafic ICs, ic/ = level_008, ic_pvar_00001 = x_HII(IC) 1.2e-3), levels 8-12,
quasi-Lagrangian refinement (m_refine 16), to z = 5.  Plain RAMSES recipes, nothing tuned to mimic dyablo:
  star formation  sf_model = 0: constant efficiency eps_star = 0.03 per free-fall time above n_H > max(0.1 cm^-3, 200 x mean
                  baryon density), Poisson draws of 1e4 Msun particles (m_star 0.12938 x mass_sph)
  SN feedback     purely thermal (f_w = 0, no delayed cooling), eta_sn = 0.2, 1e51 erg per 10 Msun, after t_sne = 10 Myr
  cooling         H-only RT non-equilibrium chemistry (X = 1), no metals, no UV background
  radiation       one ionizing group, stellar emission from sed/ = sed_ssp300_bb5e4 (BPASS v2.2.1 M_max 300, Z = 0.001,
                  ionizing photon rate Q(age), 5e4 K black-body shape -> group egy 20.28 eV, csn 2.93e-18, cse 2.49e-18 cm^2),
                  rt_esc_frac = 1, GLF fluxes, rt_otsa = .false. (case A with local (A-B) re-emission)
Four runs: rt_c_fraction 0.01 / 0.1  x  rt_nsubcycle 1 / 100.
usage: python make_nml.py OUTDIR   (writes OUTDIR/<name>/<name>.nml)
"""
import os
import sys

TEMPLATE = """! box B reionization run {name} (official RAMSES-RT, study/reio/make_nml.py): rt_c_fraction = {c}, rt_nsubcycle = {n}
! sf_model 0 (eps_star 0.03), thermal SN (eta_sn 0.2, t_sne 10 Myr), BPASS M_max 300 Z 0.001 SED (sed/), H only, to z = 5.
! Run dir layout: ic/ (grafic files + ic_pvar_00001), sed/, this file.
&RUN_PARAMS
cosmo=.true.
pic=.true.
poisson=.true.
hydro=.true.
rt=.true.
nrestart=0
nremap=10
nsubcycle=1,1,2,2,2,2
ncontrol=1
verbose=.false.
/
&AMR_PARAMS
levelmin=8
levelmax=12
ngridmax=150000
npartmax=200000
nexpand=1
/
&INIT_PARAMS
filetype='grafic'
initfile(1)='ic'
omega_b=0.049
/
&OUTPUT_PARAMS
aout=0.020, 0.030, 0.040, 0.050, 0.055, 0.060, 0.065, 0.070, 0.075, 0.080, 0.085, 0.090, 0.095, 0.100, 0.105, 0.110, 0.115, 0.120, 0.125, 0.130, 0.135, 0.140, 0.145, 0.150, 0.155, 0.160, 0.165
aend=0.16666667
walltime_hrs=24.
minutes_dump=10.
/
&POISSON_PARAMS
epsilon=1d-4
/
&HYDRO_PARAMS
gamma=1.6666667
courant_factor=0.8
scheme='muscl'
riemann='hllc'
slope_type=1
pressure_fix=.true.
beta_fix=0.0
/
&REFINE_PARAMS
m_refine=5*16.
interpol_var=1
interpol_type=0
/
&SF_PARAMS
sf_model=0
eps_star=0.03
n_star=0.1
del_star=200.
T2_star=0.
g_star=1.
m_star=0.12938
randomize_sf=.true.
/
&FEEDBACK_PARAMS
eta_sn=0.2
yield=0.1
f_w=0.
t_sne=10.
delayed_cooling=.false.
/
&COOLING_PARAMS
cooling=.true.
metal=.false.
haardt_madau=.false.
self_shielding=.false.
z_ave=0.
/
&RT_PARAMS
X=1d0
Y=0d0
isHe=.false.
rt_star=.true.
sed_dir='sed'
sedprops_update=-1
rt_esc_frac=1d0
rt_flux_scheme='glf'
rt_courant_factor=0.8
rt_c_fraction={c}
rt_nsubcycle={n}
rt_otsa=.false.
rt_is_init_xion=.false.
rt_pressBoost=0d0
/
&RT_GROUPS
group_csn(1,:)=2.93045d-18
group_cse(1,:)=2.49351d-18
group_egy=20.2766
/
"""

RUNS = [(c, n) for c in ("0.01", "0.1") for n in ("1", "100")]

if __name__ == "__main__":
    top = sys.argv[1]
    for c, n in RUNS:
        name = f"B_c{c}_n{n}"
        os.makedirs(f"{top}/{name}", exist_ok=True)
        with open(f"{top}/{name}/{name}.nml", "w") as f:
            f.write(TEMPLATE.format(name=name, c=c, n=n))
        print(name)
