#!/bin/bash
cd /tmp/claude-0/-home-user-amazing-source/49131984-2716-5d69-b23f-43f8edf7279d/scratchpad/explore2/b5-ncorr
export OMP_NUM_THREADS=1
R=/home/user/amazing-source/srg-asymmetry/results/code99/rigidity/rank22_random800.txt
for spec in "24 1" "26 -1" "28 1"; do set -- $spec; m=$1; d=$2
  NCFG=5 nice -n 15 timeout 100 ./ncorr real $R $m $d 300000 star:0 >> res_star.txt
  NCFG=2 nice -n 15 timeout 100 ./ncorr real $R $m $d 30000 line:1 >> res_line.txt
  NCFG=2 nice -n 15 timeout 80 ./ncorr real $R $m $d 10000 full >> res_full.txt
  NCFG=1 nice -n 15 timeout 150 ./ncorr real $R $m $d 300000 grow >> res_grow.txt
  NCFG=3 nice -n 15 timeout 100 ./ncorr real $R $m $d 0 est:60:line:1 >> res_est.txt
  NCFG=3 nice -n 15 timeout 100 ./ncorr real $R $m $d 0 est:60:full >> res_est.txt
done
echo ALLDONE > runall.done
