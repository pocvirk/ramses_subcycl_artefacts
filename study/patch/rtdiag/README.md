# patch/rtdiag: photon tallies, diagnostic only

`amr_step.f90` is the official `amr/amr_step.f90` with two additions and nothing else:
- a `rt_cons_diag` module at the top;
- hooks in `rt_step` that sum Np dV over the leaf cells before and after each operator.

The output differs only by extra `rtcd:` lines in the log, once per coarse step. The tallies are cumulative since the (re)start:

| tally | what it counts |
|---|---|
| `emit` | stellar injection (`star_RT_feedback`) |
| `transp` | transport on the level's own cells (`rt_godunov_fine`) |
| `reflux` | transport into the coarser level's leaf cells (non-zero only with `rt_nsubcycle=1`) |
| `chem` | chemistry, including recombination emission (`cooling_fine`) |
| `floor` | `rt_set_uold`: photon floor and flux limiter |
| `src` | namelist sources (`add_rt_sources`) |
| `Ntot` | all leaf photons |

Lines `rtcd L` give the same tallies per level. A conservative transport has `sum(transp + reflux) = 0`.

Build (in a separate worktree so that the official binary is untouched):

    make NDIM=3 RT=1 NIONS=1 NGROUPS=1 NMETALS=0 MPI=1 COMPILER=GNU MPIF90=mpif90 EXEC=ramses_rt1diag PATCH=../study/patch/rtdiag

Parse the tallies with `study/tools/rtcd_parse.py`.
