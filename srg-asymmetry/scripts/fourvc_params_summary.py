"""Summarise work/fourvc_params200.txt after two refinements of the value alpha = C(lam,2):
it means the graph is a partial quadrangle, so the lines (cliques of size lam+2) need (lam+1) | k and
(lam+1)(lam+2) | n k.  Prints the class counts and the lists of non-intermediate parameter sets."""
import re, collections, sys
rows = []
for l in open(sys.argv[1] if len(sys.argv) > 1 else 'results/fourvc/params200.txt'):
    m = re.match(r'\((\d+),(\d+),(\d+),(\d+)\) .*allowed alpha \[(.*)\]', l.strip())
    if not m: continue
    n, k, lam, mu = map(int, m.groups()[:4]); al = [int(x) for x in m.group(5).split(',') if x.strip()]
    C2 = lam * (lam - 1) // 2
    if C2 in al and (k % (lam + 1) or (n * k) % ((lam + 1) * (lam + 2))): al.remove(C2)
    if not al: cls = 'no 4VC graph possible'
    elif al == [C2]: cls = 'partial quadrangle only (blind)'
    elif al == [0]: cls = 'K4-free only'
    elif set(al) <= {0, C2}: cls = 'partial quadrangle or K4-free'
    else: cls = 'intermediate values allowed'
    rows.append((n, k, lam, mu, cls, al))
c = collections.Counter(r[4] for r in rows)
print(len(rows), 'feasible parameter sets with n <= 200, k <= 90 (one of each complementary pair counted separately)')
for k_, v in c.most_common(): print(f'  {v:4d}  {k_}')
for cls in ['no 4VC graph possible', 'K4-free only', 'partial quadrangle or K4-free', 'partial quadrangle only (blind)']:
    print(cls + ':', ' '.join(f'({n},{k},{l},{m})' for n, k, l, m, c_, _ in rows if c_ == cls))
