"""Namelists of the idealized RT subcycling tests (official RAMSES, riker 2026-12-28).

Gas: Iliev et al. 2006 test 1 (uniform n_H = 1e-3 cm^-3, pure H, T = 1e4 K held by rt_TConst, x_HII(0) = 1.2e-3),
15 kpc periodic box, point source 5e48 photons/s at the box centre (monochromatic 13.6 eV, constant rate),
static nested refinement from geometry: levelmin 5 (32^3), L6 within r = 4 kpc, L7 within r = 2 kpc.
  config A: refined spheres centred on the source  -> the front goes fine -> coarse
  config B: refined spheres centred 5 kpc away     -> the front goes coarse -> fine
Two physics variants:
  S (Stromgren): sigma = 6.3e-18 cm^2, 300 Myr, an output every 5 Myr
     budget: Q t = N_flight + Delta N_HII + int alpha_B n_e n_HII dV dt  (case B, rt_otsa)
  V: = S for config A, nsub 100, outputs every 100 Myr only (bitwise check against the 2026-12-16 runs)
  T (transparent): sigma = 0, no absorption: N_flight must equal Q t exactly (periodic box, photons never leave)
     c = 0.01 c: 40 Myr, an output every 1 Myr; c = 0.1 c: 4 Myr, an output every 0.1 Myr
     (outputs happen at coarse steps only: with rt_nsubcycle = 100 the coarse step is ~4 Myr at 0.01 c, ~0.4 Myr at 0.1 c)
usage: python make_nml.py OUTDIR   (writes OUTDIR/<name>/<name>.nml and prints the run names)
"""
import os
import sys

TEMPLATE = """! idealized RT subcycling test {name} (official RAMSES, study/ideal/make_nml.py)
! {desc}
&RUN_PARAMS
hydro=.true.
rt=.true.
pic=.false.
poisson=.false.
nrestart=0
nremap=0
verbose=.false.
/
&AMR_PARAMS
levelmin=5
levelmax=7
ngridmax=20000
nexpand=1
boxlen=15.
/
&INIT_PARAMS
nregion=1
region_type(1)='square'
x_center=7.5
y_center=7.5
z_center=7.5
length_x=100.0
length_y=100.0
length_z=100.0
exp_region=10.0
d_region=1d-3
p_region=8.69869d-8
var_region(1,1)=1.2d-3
/
&OUTPUT_PARAMS
delta_tout={dtout}
tend={tend}
/
&HYDRO_PARAMS
gamma=1.4
courant_factor=0.8
scheme='muscl'
slope_type=1
/
&COOLING_PARAMS
cooling=.true.
/
&UNITS_PARAMS
units_density=1.66d-24
units_time=3.1557d13
units_length=3.0857d21
/
&REFINE_PARAMS
m_refine=10*0.
x_refine=10*{xref}
y_refine=10*7.5
z_refine=10*7.5
r_refine=8.,4.,8*-1.
exp_refine=10*2.
/
&RT_PARAMS
X=1d0
Y=0d0
isHe=.false.
rt_TConst=1d4
rt_flux_scheme='glf'
rt_courant_factor=0.8
rt_c_fraction={c}
rt_nsubcycle={n}
rt_otsa=.true.
rt_is_init_xion=.false.
rt_nsource=1
rt_source_type(1)='point'
rt_src_x_center=7.5
rt_src_y_center=7.5
rt_src_z_center=7.5
rt_src_length_x=1.0
rt_src_length_y=1.0
rt_src_length_z=1.0
rt_n_source=5.d48
/
&RT_GROUPS
group_csn={sig}
group_cse={sig}
group_egy=13.6d0
/
"""
# (units: time in Myr, length in kpc; r_refine is a diameter: xn = 2 |x - x_c| / r_refine)

CFG = {"A": 7.5, "B": 12.5}


def runs():
    out = []
    for phys in ("S", "T"):
        for cfg in ("A", "B"):
            for c in ("0.01", "0.1"):
                ns = ("1", "10", "100") if (phys, cfg) == ("S", "A") else ("1", "100")
                for n in ns:
                    out.append((phys, cfg, c, n))
    # V: config A Stromgren with the 2026-12-16 output cadence (outputs at 100, 200, 300 Myr only), to check that
    # the official code reproduces the earlier REDS diagnostic-build runs bit for bit (same time steps)
    out += [("V", "A", "0.01", "100"), ("V", "A", "0.1", "100")]
    return out


def namelist(phys, cfg, c, n):
    name = f"{phys}{cfg}_c{c}_n{n}"
    if phys in "SV":
        sig, tend, dtout = "6.3d-18", "300.", ("5." if phys == "S" else "100.")
        what = "Stromgren (sigma 6.3e-18 cm^2)" + ("" if phys == "S" else ", outputs every 100 Myr")
    else:
        sig = "0.d0"
        tend, dtout = ("40.", "1.") if c == "0.01" else ("4.", "0.1")
        what = "transparent (sigma = 0)"
    where = "on the source" if cfg == "A" else "5 kpc from the source"
    desc = (f"{what}; L7 within r = 2 kpc, L6 within r = 4 kpc, centred {where}; "
            f"c_red = {c} c, rt_nsubcycle = {n}")
    return name, TEMPLATE.format(name=name, desc=desc, dtout=dtout, tend=tend, xref=CFG[cfg], c=c, n=n, sig=sig)


if __name__ == "__main__":
    top = sys.argv[1]
    for r in runs():
        name, txt = namelist(*r)
        os.makedirs(f"{top}/{name}", exist_ok=True)
        with open(f"{top}/{name}/{name}.nml", "w") as f:
            f.write(txt)
        print(name)
