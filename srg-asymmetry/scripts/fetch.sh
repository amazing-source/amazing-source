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

# Latin squares of order 7 and 8, one representative of each main class (B. D. McKay,
# https://users.cecs.anu.edu.au/~bdm/data/latin.html), converted to Latin square graphs.
# The order 8 file is served gzip-compressed.
mkdir -p latin
for f in latin_mc7.txt latin_mc8.txt; do
  [ -e "latin/$f" ] || { curl -sS -m 300 -o "latin/$f.raw" "https://users.cecs.anu.edu.au/~bdm/data/$f";
    if gzip -t "latin/$f.raw" 2>/dev/null; then gunzip -c "latin/$f.raw" > "latin/$f"; rm "latin/$f.raw"; else mv "latin/$f.raw" "latin/$f"; fi; }
done
gcc -O2 -o scripts/latin2g6 scripts/latin2g6.c
scripts/latin2g6 < latin/latin_mc7.txt > g6/ls7.g6
scripts/latin2g6 < latin/latin_mc8.txt > g6/ls8.g6
