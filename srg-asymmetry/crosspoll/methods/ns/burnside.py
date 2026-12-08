import sys
from math import factorial
sys.path.insert(0, sys.argv[1])
from frame_ns import Frame

def partitions(n, maxp=None):
    if maxp is None: maxp = n
    if n == 0: yield []; return
    for k in range(min(n, maxp), 0, -1):
        for rest in partitions(n - k, k): yield [k] + rest

def orbit_counts(m, D):
    F = Frame(m)
    order = 2 ** m * factorial(m)
    tot = [0] * (D + 1)
    for npos in range(m + 1):
        for lam in partitions(npos):
            for mu in partitions(m - npos):
                # build element: positive cycles lam, negative cycles mu
                perm = [0] * m; sg = [0] * m; i = 0
                cent = 1
                from collections import Counter
                for parts, neg in ((lam, 0), (mu, 1)):
                    for L in parts:
                        idx = list(range(i, i + L))
                        for a, b in zip(idx, idx[1:] + idx[:1]): perm[a] = b
                        sg[idx[0]] = neg
                        i += L
                    for L, cnt in Counter(parts).items():
                        cent *= (2 * L) ** cnt * factorial(cnt)
                g = (perm, sg)
                # cycle type on edges
                seen = [False] * F.nvar; cyc = []
                for e in range(F.nvar):
                    if seen[e]: continue
                    L = 0; f = e
                    while not seen[f]:
                        seen[f] = True; f = F.act_edge(g, f); L += 1
                    cyc.append(L)
                poly = [0] * (D + 1); poly[0] = 1
                for L in cyc:
                    if L > D: continue
                    for k in range(D, L - 1, -1): poly[k] += poly[k - L]
                csize = order // cent
                for k in range(D + 1): tot[k] += csize * poly[k]
    return [t // order for t in tot]

for m in map(int, sys.argv[2].split(',')):
    c = orbit_counts(m, int(sys.argv[3]))
    cum = [sum(c[:k + 1]) for k in range(len(c))]
    print(f"m={m}: orbits by degree {c}; cumulative {cum}", flush=True)
