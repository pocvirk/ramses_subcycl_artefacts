# RT subcycling artefacts in RAMSES-RT

This directory holds everything needed to reproduce the study. The code itself is the **official, unmodified RAMSES**
(github.com/ramses-organisation/ramses, branch `dev` at 2ed218ef). Nothing outside `study/` differs from upstream.

The question is whether RAMSES-RT conserves photons when the radiative transfer is subcycled (`rt_nsubcycle > 1`) on an
AMR hierarchy with adaptive time steps, and how much any artefact changes the photon escape in a reionization run.

## Build (riker, gcc 14.2 + mpich 5.0.1)

    cd bin
    make NDIM=3 RT=1 NIONS=1 NGROUPS=1 NMETALS=0 MPI=1 COMPILER=GNU MPIF90=mpif90 EXEC=ramses_rt1     # -> ramses_rt13d

The build has hydro, one ionizing group and H only (`NMETALS=0`, so the first passive scalar is x_HII).

## Layout

| path | content |
|---|---|
| `tools/ramses_io.py` | standalone numpy reader for leaf cells of amr/hydro/rt outputs; photons per cell (`photon_flux_NN` = rt_c Np) |
| `ideal/make_nml.py` | namelists of the idealized tests (Iliev test-1 gas, point source, static nested refinement) |
| `ideal/run_ideal.sl` | Slurm job that runs all idealized tests in parallel (12 ranks each) |
| `ideal/budget.py` | photon budget from snapshots: Q t = N_flight + Delta N_HII + int alpha_B n_e n_HII dV dt + residual |
| `ideal/plot_ideal.py` | figure of the idealized tests |
| `reio/make_nml.py` | box B reionization namelists: sf_model 0, thermal SN, BPASS SED, c 0.01/0.1 x nsub 1/100 |
| `reio/run_reio.slurm`, `reio/chain.sh` | job script (restart from the last complete output) and resubmission loop |
| `reio/sed_ssp300_bb5e4/` | RAMSES-RT SED directory: BPASS v2.2.1 M_max 300 Z 0.001 Q(age) on a 5e4 K black-body shape (`make_sed_ssp300.py`) |

## Idealized tests

- **S (Stromgren):** uniform n_H = 1e-3 cm^-3, T fixed at 1e4 K, Q = 5e48 photons/s, sigma = 6.3e-18 cm^2, run for 300 Myr.
  The 15 kpc periodic box has levelmin 5. L6 covers r < 4 kpc and L7 covers r < 2 kpc.
  - Config A centres the refined spheres on the source, so the front crosses from fine to coarse.
  - Config B centres them 5 kpc away, so the front crosses from coarse to fine.
- **T (transparent):** same setup with sigma = 0. In the periodic box no photon can leave, so the photons in flight must equal Q t exactly.
- **V:** S config A with nsub 100 and outputs every 100 Myr. It checks the official build bit for bit against the earlier REDS diagnostic runs.
