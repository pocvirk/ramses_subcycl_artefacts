#!/bin/bash
# Resubmit run_reio.slurm on RUNDIR until RUNDIR/done, at most NMAX jobs; stop if a job ends at the same a as the
# previous one (crash loop).  usage: [EXE=...] [NTPN=ranks per node, default 128] nohup ./chain.sh RUNDIR NODES NMAX > chain_RUN.log 2>&1 &
RUNDIR=$(readlink -f "$1"); N=$2; NMAX=$3; prev=""; here=$(dirname "$(readlink -f "$0")")
EXE=${EXE:-$(readlink -f $here/../../bin/ramses_rt13d)}
for i in $(seq 1 $NMAX); do
  [ -f $RUNDIR/done ] && { echo "DONE"; exit 0; }
  j=$(sbatch --parsable -J sc_$(basename $RUNDIR) -N $N --ntasks-per-node=${NTPN:-128} -o $RUNDIR/slurm-%j.out --export=ALL,EXE=$EXE $here/run_reio.slurm $RUNDIR) || exit 1
  echo "job $i: $j submitted $(date +%m-%d_%H:%M)"
  while squeue -h -j $j 2>/dev/null | grep -q .; do sleep 120; done
  a=$(grep "Fine step" $RUNDIR/run.log | tail -1 | sed 's/.*a=\s*\(\S*\).*/\1/')
  echo "job $i: $j $(sacct -j $j -X -n -o State,Elapsed | xargs) a= $a"
  [ "$a" = "$prev" ] && { echo "no progress: stop"; exit 1; }; prev=$a
done
