"""Completeness check for the g = 32 rung (CODE99 Corollary 10.3).
Usage: code99_rung32_verify.py WORKDIR [filter log] [survivor list (LEAF lines)] [its code99_rigidity output]
(1) The filter log has exactly one verdict per enumerated leaf (same multiset of (x, b, r, phi)).
(2) Every pair-orbit of the three part lists has a DONE line.
(3) Every SURVIVE leaf is excluded by Theorem 10.8 (rigidity output) or has INFEASIBLE in a skeleton-check log;
    every SURVIVE(codim..) leaf has DEAD.
(4) Tallies by rank and verdict."""
import glob, os, sys, collections
HERE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.getcwd()   # WORKDIR with leaves18_part*.txt, part*.txt and the logs
leaves = collections.Counter(); done = set()
for f in sorted(glob.glob(os.path.join(HERE, 'leaves18_part*.txt'))):
    for line in open(f):
        t = line.split()
        if not t: continue
        if t[0] == 'LEAF' and len(t) == 5: leaves[(t[1], t[2], t[3], t[4])] += 1
        elif t[0] == 'DONE': done.add((t[1], t[2]))
orbits = set()
for f in ('part0.txt', 'part1.txt', 'part2.txt'):
    for line in open(os.path.join(HERE, f)):
        t = line.split()
        if len(t) >= 2: orbits.add((t[0], t[1]))
logc = collections.Counter(); verdict = {}; byrank = collections.Counter()
for line in open(os.path.join(HERE, sys.argv[2] if len(sys.argv) > 2 else 'filter18_log.txt')):
    t = line.split()
    if len(t) != 5: continue
    key = (t[0], t[1], t[2], t[3]); logc[key] += 1; verdict[key] = t[4]; byrank[(int(t[2]), t[4])] += 1
print(f'(1) leaves {sum(leaves.values())} (distinct {len(leaves)}), filter verdicts {sum(logc.values())} (distinct {len(logc)}), '
      f'multisets equal: {leaves == logc}')
print(f'(2) pair-orbits {len(orbits)}, with DONE line {len(orbits & done)}, missing {len(orbits - done)}')
surv = {k for k, v in verdict.items() if v == 'SURVIVE'}; codim = {k for k, v in verdict.items() if v.startswith('SURVIVE(')}
checked = {}
for f in glob.glob(os.path.join(HERE, 'survivors_log.txt')) + glob.glob(os.path.join(HERE, 'survlog_p*.txt')):
    for line in open(f):
        t = line.split()
        if len(t) < 5: continue
        key = (t[0], t[1], t[2], t[3]); checked[key] = 'INFEASIBLE' in line
codimd = {}
for f in glob.glob(os.path.join(HERE, 'survivors_codim_log.txt')) + glob.glob(os.path.join(HERE, 'codim_p*_log.txt')):
    for line in open(f):
        t = line.split()
        if len(t) < 5: continue
        codimd[(t[0], t[1], t[2], t[3])] = ' DEAD ' in line
print(f'(3) SURVIVE leaves {len(surv)}: checked {sum(1 for k in surv if k in checked)}, INFEASIBLE '
      f'{sum(1 for k in surv if checked.get(k))}; SURVIVE(codim) leaves {len(codim)}: decided '
      f'{sum(1 for k in codim if k in codimd)}, DEAD {sum(1 for k in codim if codimd.get(k))}')
print('(4) by rank and verdict:')
for (r, v), c in sorted(byrank.items()): print(f'    rank {r} {v}: {c}')
rig = {}
if len(sys.argv) > 4:
    lst = [l.split() for l in open(sys.argv[3]) if l.startswith('LEAF')]
    for line in open(sys.argv[4]):
        t = line.split()
        if len(t) < 3 or t[0] != 'cfg': continue
        i = int(t[1].rstrip(':')) - 1; key = tuple(lst[i][1:5])
        exc = ('EMPTY' in line) or ('-> INFEASIBLE' in line) or line.rstrip().endswith('SIGN')
        rig[key] = rig.get(key, True) and exc          # every line of a leaf (both discriminant classes) must exclude it
    print(f'(3b) Theorem 10.8 on the survivor list: {len(rig)} leaves, excluded {sum(rig.values())}; SURVIVE leaves '
          f'excluded by it: {sum(1 for k in surv if rig.get(k))}')
ok = (leaves == logc and not (orbits - done) and all(rig.get(k) or checked.get(k) for k in surv) and all(codimd.get(k) for k in codim))
print('ALL LEAVES EXCLUDED' if ok else 'INCOMPLETE OR NOT ALL EXCLUDED')
