#!/bin/bash
# Download E. Spence's catalogues of strongly regular graphs and convert them to graph6.
# Source: https://www.maths.gla.ac.uk/~es/srgraphs.php
set -e
cd "$(dirname "$0")/.."
mkdir -p data g6
for f in 5-2-0-1 9-4-1-2 10-3-0-1 13-6-2-3 15-6-1-3 16-5-0-2 16-6-2-2 17-8-3-4 21-10-3-6 25-8-3-2 \
         25-12-5-6 26-10-3-4 27-10-1-5 28-12-6-4 29-14-6-7 35-18-9-9.bz2 36-10-4-2 36-14-4-6 36-14-7-4 \
         36-15-6-6.bz2 37-18-8-9.bz2 40-12-2-4 45-12-3-3 49-12-5-2 50-21-8-9 64-18-2-6; do
  [ -e "data/${f%.bz2}" ] || { curl -sS -m 300 -o "data/$f" "https://www.maths.gla.ac.uk/~es/SRGs/$f"; case $f in *.bz2) bunzip2 -f "data/$f";; esac; }
done
for f in data/*; do python3 scripts/to_g6.py "$f" "g6/$(basename "$f").g6"; done
