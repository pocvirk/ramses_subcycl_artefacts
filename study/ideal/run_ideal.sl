#!/bin/bash
#SBATCH -A ast031
#SBATCH -J sc_ideal
#SBATCH -o sc_ideal-%j.out
#SBATCH -t 12:00:00
#SBATCH -p batch
#SBATCH -N 2
#SBATCH -c 1
#SBATCH --ntasks-per-node=128
#SBATCH --exclusive
#SBATCH --hint=nomultithread
# idealized RT subcycling tests (study/ideal/make_nml.py), official RAMSES-RT, 12 MPI ranks per run, all runs in parallel
# usage (from study/ideal/): sbatch run_ideal.sl RUNDIR [run names...]   (RUNDIR holds <name>/<name>.nml from make_nml.py; default: all)
module load gcc/14.2.0 mpich/5.0.1
# submit from study/ideal/ (or set EXE): the binary is the official build bin/ramses_rt13d
EXE=${EXE:-$(readlink -f $SLURM_SUBMIT_DIR/../../bin/ramses_rt13d)}
I=$1; shift
names=${@:-$(cd $I && ls -d [STV]?_c*_n* )}
for d in $names; do
  (cd $I/$d && srun --exact -N 1 -n 12 -c 1 --cpu-bind=cores $EXE $d.nml > run.log 2>&1; echo "rc=$? $(date)" >> run.log) &
  sleep 1
done
wait
