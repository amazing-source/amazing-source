#!/bin/bash
# tail.sh X B OUTDIR [BINDIR]
# Tail phase of the g = 36 run: settle the R19- leaves (Gram rank <= 19) of pair-orbit (X,B), which run_part.sh only
# counts.  enum36 -streamtags 16 streams exactly the R19- leaves; radfast prod settles them.  Lines that are not a
# refutation (LIMIT, unsupported rank, ...) are kept in OUTDIR/tX_B.nonref.  OUTDIR/tX_B.sum ends with OK iff every R19-
# leaf of the orbit was refuted.
X=$1; B=$2; OUT=$3; BIN=${4:-$(dirname "$0")/bin}
DAT=${DAT:-$(cd "$(dirname "$0")" && pwd)/../../results/code99/two_star_dfs_all.dat}
mkdir -p "$OUT"; t="$OUT/t${X}_${B}"
[ -s "$t.sum" ] && { cat "$t.sum"; exit 0; }
rm -f "$t".*; echo "$X $B" > "$t.lst"; mkfifo "$t.flow"
"$BIN/radfast" prod "$t.flow" 2> "$t.low.err" \
  | awk -v nr="$t.nonref" '/^cfg/ { n++; if ($0 ~ /-> INFEASIBLE/) i++; else { print $0 >> nr; e++ } } END { printf "%d %d %d\n", n, i, e }' > "$t.cnt" & P=$!
s=$(date +%s)
"$BIN/enum36" -n 12 -d "$DAT" -streamtags 16 "$t.lst" 2> "$t.enum.err" | "$BIN/route36" "$DAT" 4> "$t.flow" 5> "$t.orb" 2> "$t.route.err"
rc=$?; wait $P; r=$?; e=$(date +%s); rm -f "$t.flow" "$t.lst"
awk -v rc=$rc -v r=$r -v wall=$((e-s)) -v X=$X -v B=$B -v cnt="$t.cnt" '
  /^#ORB/ { for (i=1;i<=NF;i++){ n=split($i,kv,"="); if(n==2) T[kv[1]]=kv[2] } }
  END { getline l < cnt; split(l, a, " ");
        ok = (rc==0 && r==0 && T["R19-"]!="" && a[1]==T["R19-"] && a[2]==a[1]) ? "OK" : "CHECK";
        printf "TAIL %s %s %s | orbit R19-=%s chk=%s | low n=%d inf=%d non=%d | rc=%d,%d wall=%ds\n", X, B, ok, T["R19-"], T["chk"], a[1], a[2], a[3], rc, r, wall }' "$t.orb" > "$t.sum.tmp" && mv "$t.sum.tmp" "$t.sum"
rm -f "$t.cnt"; cat "$t.sum"
