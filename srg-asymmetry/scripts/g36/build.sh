#!/bin/bash
# build.sh [BINDIR]: build the g = 36 production binaries (needs g++ and an AVX-512 CPU with BW/VBMI/VBMI2/VPOPCNTDQ).
#   enum36 (r19 enumerator), route36 (stream router), fast22p_prod (rank-22 star engine, PGO), radfast (ranks 21-19, PGO)
set -e
cd "$(dirname "$0")"; B=${1:-bin}; mkdir -p "$B"
for f in avx512bw avx512vbmi avx512_vbmi2 avx512_vpopcntdq; do grep -qw $f /proc/cpuinfo || { echo "CPU lacks $f"; exit 1; }; done
g++ -O2 -march=native -o "$B/enum36" enum36.cpp
g++ -O2 -o "$B/route36" route36.cpp
T=$(mktemp -d)
# profile-guided builds (training sets train22.txt / train_rf.txt are disjoint from the validation sets)
g++ -O2 -march=native -fprofile-generate -fprofile-update=single -fprofile-dir=$T/f22 -o $T/f22gen fast22p.cpp
$T/f22gen pipe train22.txt ocn=1 > /dev/null 2>&1
g++ -O2 -march=native -fprofile-use -fprofile-correction -fprofile-dir=$T/f22 -o "$B/fast22p_prod" fast22p.cpp
g++ -O2 -march=native -fprofile-generate -fprofile-dir=$T/rf -o $T/rfgen radfast.cpp
$T/rfgen prod train_rf.txt > /dev/null 2>&1
g++ -O2 -march=native -fprofile-use -fprofile-correction -fprofile-dir=$T/rf -o "$B/radfast" radfast.cpp
rm -rf $T
echo "built: $(cd $B && md5sum enum36 route36 fast22p_prod radfast | awk '{printf "%s:%s ", $2, substr($1,1,8)}')"
