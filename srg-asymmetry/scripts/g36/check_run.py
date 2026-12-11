"""Completeness check of an enum36 run.  usage: python3 -I check_run.py orbits_all.txt out1.txt [out2.txt ...]
Every orbit of the list must have exactly one ORB (or #ORB) line.  Prints totals per tag and the summed checksum
(sum mod 2^64 of the per-orbit chk = sum of leafhash over all canonical sign-valid leaves).
For -nosign outputs it also prints the number of all classes, to compare with Burnside:
  N_all = 187381431482 + (2 + F3)/3,  F3 = number of Gamma0-orbits fixed by the 3-cycle (F3 = 1 mod 3), i.e. > 187381431482."""
import sys
want = [tuple(map(int, l.split())) for l in open(sys.argv[1]) if l.strip()]
seen = {}
for fn in sys.argv[2:]:
    for l in open(fn):
        if l.startswith('ORB ') or l.startswith('#ORB '):
            p = l.split(); o = (int(p[1]), int(p[2]))
            d = dict(t.split('=', 1) for t in p if '=' in t)
            seen.setdefault(o, []).append(d)
missing = [o for o in want if o not in seen]; dup = [o for o in seen if len(seen[o]) > 1]; extra = [o for o in seen if o not in set(want)]
print('orbits in list %d, with output %d, missing %d, duplicated %d, not in list %d' % (len(want), len(seen), len(missing), len(dup), len(extra)))
if missing: print('missing (first 20):', missing[:20])
tot = {k: 0 for k in ['acc', 'R22', 'DISC', 'R21', 'R20', 'R19-', 'acc_invalid']}; chk = 0
for o, ds in seen.items():
    d = ds[0]
    for k in tot:
        if k in d: tot[k] += int(d[k])
    chk = (chk + int(d['chk'], 16)) % (1 << 64)
print('sign-valid canonical leaves %d : R22 %d DISC %d R21 %d R20 %d R19- %d ; checksum %016x' % (tot['acc'], tot['R22'], tot['DISC'], tot['R21'], tot['R20'], tot['R19-'], chk))
if tot['acc_invalid']:
    print('all classes (nosign) %d  (Burnside: > 187381431482, = 187381431482 + (2+F3)/3)' % (tot['acc'] + tot['acc_invalid']))
