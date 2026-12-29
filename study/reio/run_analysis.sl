#!/bin/bash
#SBATCH -A ast031
#SBATCH -J sc_ana
#SBATCH -o %x-%j.out
#SBATCH -t 12:00:00
#SBATCH -p batch
#SBATCH -N 1
#SBATCH -c 1
#SBATCH --ntasks-per-node=128
#SBATCH --exclusive
# Analysis of a finished box B run: global history + photon budget (history.py), then the halo dashboard
# (riker copy of the dyablo_tools reionization dashboard: FoF halos, SMHM, f_esc through R_vir, IGM averages).
# usage (from study/reio/): sbatch run_analysis.sl RUNDIR "SNAPS"      (SNAPS: output numbers for the halo analysis)
module load gcc/14.2.0 mpich/5.0.1 hdf5/1.14.6-mpi python/3.14.5
T=/lustre/orion/ast031/proj-shared/pocvirk/CoDaIII/prod_sr/pocvirk/ramses_REDS_runs/tools
. $T/venv/bin/activate
RUN=$(readlink -f $1); SNAPS=$2; HERE=$SLURM_SUBMIT_DIR
python $HERE/history.py $RUN --nproc 64 > $RUN/history.txt 2>&1
echo "history done $(date)"
export FOF_DYABLO=$T/dyablo_tools/dyablo_fof/fof RAMSES_READ_NPROC=64
python -I -W ignore $T/dyablo_tools/dashboard_dyablo_reio/run_dashboard.py $RUN \
   --ref /ccs/home/pocvirk/powork/ramses_REDS/reds/reference/runs/dyablo_fid_c0.1_f1 --name $(basename $RUN) \
   --snap $SNAPS --nproc 32 --fof-launcher "srun -n 64 -c 1 --overlap"
echo "dashboard done $(date)"
