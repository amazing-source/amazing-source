#!/bin/bash
# run_part.sh X B K M OUTDIR [BINDIR]
# g = 36 pipeline for part K of M of pair-orbit (X,B).
#   enum36 -stream -skipdisc (whole orbit; cheap)  |  route36 DATA K M  (keeps leaves with running index = K mod M)
#     fd 3: R22 leaves  -> fast22p_prod pipe - ocn=1
#     fd 4: R21/R20 leaves -> radfast prod   (R19- leaves are counted, not routed: they are settled in the tail phase, tail.sh)
# Engine outputs are not stored: they are streamed through a counter that keeps every line that is NOT a refutation
# (ESCALATE / LIMIT / FEASIBLE / unsupported / anything else) in OUTDIR/oX_B_pK_M.nonref, and the counts in the .sum line.
# The .sum line ends with OK iff every routed leaf received INFEASIBLE from its engine, else CHECK.
X=$1; B=$2; K=$3; M=$4; OUT=$5; BIN=${6:-$(dirname "$0")/bin}
DAT=${DAT:-$(cd "$(dirname "$0")" && pwd)/../../results/code99/two_star_dfs_all.dat}
mkdir -p "$OUT"; t="$OUT/o${X}_${B}_p${K}_${M}"
[ -s "$t.sum" ] && { cat "$t.sum"; exit 0; }          # restartable: finished parts are skipped
rm -f "$t".*; echo "$X $B" > "$t.lst"; mkfifo "$t.f22" "$t.flow"
"$BIN/fast22p_prod" pipe "$t.f22" ocn=1 flush=0 2> "$t.r22.err" \
  | awk -v nr="$t.nonref" '{ n++; if ($3 == "INFEASIBLE") i++; else { print "R22 " $0 >> nr; e++ } } END { printf "%d %d %d\n", n, i, e }' > "$t.r22.cnt" & P1=$!
"$BIN/radfast" prod "$t.flow" 2> "$t.low.err" \
  | awk -v nr="$t.nonref" '/^cfg/ { n++; if ($0 ~ /-> INFEASIBLE/) i++; else { print "LOW " $0 >> nr; e++ } } END { printf "%d %d %d\n", n, i, e }' > "$t.low.cnt" & P2=$!
s=$(date +%s)
"$BIN/enum36" -n 12 -d "$DAT" -stream -skipdisc "$t.lst" 2> "$t.enum.err" | "$BIN/route36" "$DAT" $K $M skip19 3> "$t.f22" 4> "$t.flow" 5> "$t.orb" 2> "$t.route.err"
rc=$?; wait $P1; r1=$?; wait $P2; r2=$?; e=$(date +%s)
rm -f "$t.f22" "$t.flow" "$t.lst"
awk -v rc=$rc -v r1=$r1 -v r2=$r2 -v wall=$((e-s)) -v X=$X -v B=$B -v K=$K -v M=$M -v c22="$t.r22.cnt" -v clow="$t.low.cnt" -v rerr="$t.route.err" '
  /^#ORB/ { for (i=1;i<=NF;i++){ n=split($i,kv,"="); if(n==2) T[kv[1]]=kv[2] } }
  END {
    while ((getline l < rerr) > 0) if (l ~ /^route36: part/) { split(l, a, " "); p22=a[5]; p21=a[9]; p20=a[11]; p19=a[13]; pbad=a[17] }
    getline l < c22; split(l, a, " "); n22=a[1]; i22=a[2]; e22=a[3]
    getline l < clow; split(l, b, " "); nl=b[1]; il=b[2]; el=b[3]
    ok = (rc==0 && r1==0 && r2==0 && pbad==0 && p22!="" && n22==p22 && i22==p22 && nl==p21+p20 && il==nl) ? "OK" : "CHECK";
    printf "SUM %s %s %d %d %s | orbit acc=%s R22=%s DISC=%s R21=%s R20=%s R19-=%s chk=%s | part R22=%s R21=%s R20=%s R19-(deferred)=%s | r22 n=%d inf=%d non=%d | low n=%d inf=%d non=%d | rc=%d,%d,%d wall=%ds\n",
      X, B, K, M, ok, T["acc"], T["R22"], T["DISC"], T["R21"], T["R20"], T["R19-"], T["chk"], p22, p21, p20, p19, n22, i22, e22, nl, il, el, rc, r1, r2, wall }' "$t.orb" > "$t.sum.tmp" && mv "$t.sum.tmp" "$t.sum"
rm -f "$t.r22.cnt" "$t.low.cnt"
cat "$t.sum"
