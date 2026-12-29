#!/bin/bash
#SBATCH -A ast031
#SBATCH -J sc_diag
#SBATCH -o sc_diag-%j.out
#SBATCH -t 6:00:00
#SBATCH -p batch
#SBATCH -N 8
#SBATCH -c 1
#SBATCH --ntasks-per-node=128
#SBATCH --exclusive
#SBATCH --hint=nomultithread
# diagnostic binary (rtcd photon tallies, no effect on the solution): restart the two c0.01 runs from a = 0.16
# (512 ranks each, as the originals), then the bitwise check of the diag build on the VA_c0.01_n100 idealized test.
module load gcc/14.2.0 mpich/5.0.1
EXE=/lustre/orion/ast031/proj-shared/pocvirk/CoDaIII/prod_sr/pocvirk/ramses_nomod_subcycl_study/ramses_diagbuild/bin/ramses_rt1diag3d
D=/lustre/orion/ast031/proj-shared/pocvirk/CoDaIII/prod_sr/pocvirk/ramses_nomod_subcycl_study/runs/reio_diag
for r in B_c0.01_n1_r00027 B_c0.01_n100_r00027; do
  (cd $D/$r && srun --exact -N 4 -n 512 -c 1 --cpu-bind=cores $EXE run.nml > run.log 2>&1; echo "rc=$? $(date)" >> run.log) &
  sleep 2
done
(cd $D/VA_c0.01_n100 && srun --exact -N 1 -n 12 -c 1 --overlap $EXE VA_c0.01_n100.nml > run.log 2>&1; echo "rc=$? $(date)" >> run.log) &
wait
