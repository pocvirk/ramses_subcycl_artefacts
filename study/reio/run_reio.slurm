#!/bin/bash
# One job of a box B reionization run (official RAMSES-RT). Restarts from the last COMPLETE output_NNNNN
# (info file present and > 3 files per MPI rank), so the same command continues a run after a walltime dump.
# usage: EXE=/abs/path/bin/ramses_rt13d sbatch -N NODES run_reio.slurm RUNDIR    (RUNDIR holds RUN.nml, ic/, sed/)
#SBATCH -J sc_reio
#SBATCH -o %x-%j.out
#SBATCH -t 24:00:00            # = walltime_hrs in the namelist
#SBATCH -p batch
#SBATCH -A ast031
#SBATCH --ntasks-per-node=128   # riker: 2x EPYC 9534, 128 cores/node
#SBATCH -c 1
#SBATCH --exclusive
#SBATCH --hint=nomultithread
module load gcc/14.2.0 mpich/5.0.1
RUNDIR=$(readlink -f "$1"); RUN=$(basename "$RUNDIR"); [ -x "$EXE" ] || { echo "set EXE"; exit 1; }
cd "$RUNDIR" || exit 1
[ -f done ] && { echo "$RUN done"; exit 0; }
NT=${SLURM_NTASKS:-1}
last=$(ls -d output_* 2>/dev/null | sed 's/output_0*//' | sort -n | while read n; do d=$(printf "output_%05d" $n); [ -f $d/info_$(printf %05d $n).txt ] && [ $(ls $d | wc -l) -gt $((3*NT)) ] && echo $n; done | tail -1)
sed "s/^nrestart=.*/nrestart=${last:-0}/" $RUN.nml > run.nml
echo "$RUN: nrestart=${last:-0} ntasks=$NT $(date)" | tee -a jobs.log
srun --cpu-bind=cores "$EXE" run.nml >> run.log 2>&1
rc=$?; echo "rc=$rc $(date)" | tee -a jobs.log
grep -q "Run completed" run.log && touch done
