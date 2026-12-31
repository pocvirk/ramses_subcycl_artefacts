#!/bin/bash
#SBATCH -A ast031
#SBATCH -J sc_fescage
#SBATCH -o sc_fescage-%j.out
#SBATCH -t 12:00:00
#SBATCH -c 1
#SBATCH --exclusive
# f_esc vs stellar age (fesc_age_ramses.py) for runs x scale factors, all in parallel on one node, then the plots.
# usage (from study/reio/fesc_age/): sbatch [-p batch|gpu] run_fesc_age.sl RUNS_DIR OUT_DIR "run1 run2 ..." "A1 A2 ..."
#   (npz written as OUT_DIR/<run>_a<A>.npz; the runs must have their dashboard (FoF) done)
T=/lustre/orion/ast031/proj-shared/pocvirk/CoDaIII/prod_sr/pocvirk/ramses_REDS_runs
module load gcc/14.2.0 mpich/5.0.1 hdf5/1.14.6-mpi python/3.14.5
. $T/tools/venv/bin/activate
export FOF_DYABLO=$T/tools/dyablo_tools/dyablo_fof/fof OMP_NUM_THREADS=2
REF=/ccs/home/pocvirk/powork/ramses_REDS/reds/reference/runs/dyablo_fid_c0.1_f1      # emission model only (c from the RAMSES outputs)
RUNS_DIR=$1; OUT=$2; mkdir -p $OUT; HERE=$SLURM_SUBMIT_DIR
for r in $3; do for A in $4; do
  [ -f $OUT/${r}_a$A.npz ] && continue
  python -I -W ignore $HERE/fesc_age_ramses.py $RUNS_DIR/$r $REF $r $A $OUT/${r}_a$A.npz > $OUT/log_${r}_a$A.txt 2>&1 &
done; done
wait
echo "done $(date)"
