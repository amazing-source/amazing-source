#!/bin/bash
# Exact Erdos-Renyi asymmetry check for the asymmetric conference graphs on 29 vertices.
# One graph from each complementary pair (A(G) = A(complement)).
cd "$(dirname "$0")/.."
mkdir -p work results
LOG=results/er_asymmetry_runs.log
# lemma-free rerun for the 26-vertex graph first (all non-identity permutations)
python3 scripts/dump.py 26-10-3-4 10 > work/p26_10.txt
for T in 22 24; do
  s=$(date +%s)
  ./scripts/nearsym $T 25 3 < work/p26_10.txt 2>/dev/null > work/p26_10_T${T}_MF25.out
  e=$(date +%s)
  echo "26-10-3-4 #10 T=$T MAXFIX=25 time=$((e-s))s $(grep RESULT work/p26_10_T${T}_MF25.out)" >> $LOG
done
for idx in 4 6 7 8 10 11 22 25 33; do
  python3 scripts/dump.py 29-14-6-7 $idx > work/p29_$idx.txt
  s=$(date +%s)
  ./scripts/nearsym 26 14 3 < work/p29_$idx.txt 2>/dev/null > work/p29_${idx}_T26.out
  e=$(date +%s)
  echo "29-14-6-7 #$idx T=26 MAXFIX=14 time=$((e-s))s $(grep RESULT work/p29_${idx}_T26.out) sols=$(grep -c SOL work/p29_${idx}_T26.out)" >> $LOG
done
echo DONE >> $LOG
