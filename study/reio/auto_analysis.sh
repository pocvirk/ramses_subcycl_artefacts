#!/bin/bash
# Submit run_analysis.sl once for each run directory given, as soon as it is done (RUNDIR/done); stop when all are submitted.
# usage: nohup ./auto_analysis.sh RUNDIR... > auto_analysis.log 2>&1 &
here=$(dirname "$(readlink -f "$0")")
declare -A sub
while true; do
  left=0
  for R in "$@"; do
    R=$(readlink -f $R)
    [ -n "${sub[$R]}" ] && continue
    if [ -f $R/done ]; then
      S=$(cd $R && for o in output_*; do n=${o#output_}; a=$(grep aexp $o/info_$n.txt | awk '{print $3}'); python3 -c "print(int('$n') if float('$a')>0.069 else '')"; done | xargs)
      j=$(cd $here && sbatch --parsable run_analysis.sl $R "$S"); sub[$R]=$j
      echo "$(date +%m-%d_%H:%M) $(basename $R): analysis job $j (snaps $S)"
    else
      left=$((left+1))
    fi
  done
  [ $left -eq 0 ] && { echo "all submitted"; exit 0; }
  sleep 600
done
