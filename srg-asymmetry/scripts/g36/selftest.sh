#!/bin/bash
# selftest.sh [BINDIR]: run fixed small parts through the full pipeline and compare with selftest_expected.txt
# (everything except the wall time must match).  Exit 0 and print PASS on success.
cd "$(dirname "$0")"; B=${1:-bin}; O=$(mktemp -d -p "${TMPDIR:-/tmp}")
while read X Bb K M; do ./run_part.sh $X $Bb $K $M $O "$B" > /dev/null; done << 'L'
0 1064 0 2
0 1064 1 2
1 670 0 1
2 426 0 400
2 426 399 400
0 6 0 100000
0 6 77777 100000
L
cat $O/*.sum | sed 's/ wall=[0-9]*s//' | sort > $O/got.txt
if diff -q $O/got.txt selftest_expected.txt > /dev/null; then echo "selftest PASS ($(wc -l < $O/got.txt) parts)"; rm -rf $O; exit 0
else echo "selftest FAIL"; diff $O/got.txt selftest_expected.txt; exit 1; fi
