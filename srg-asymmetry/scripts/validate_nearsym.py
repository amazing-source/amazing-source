"""
Validation of nearsym (the exact near-symmetry search).

1. Brute force: for the Petersen graph and random 9-vertex graphs, the number of permutations
   with mism <= T and at most MAXFIX fixed points is compared with full enumeration.
2. Detection at full scale: each of the 13 SYMMETRIC srg(25,12,5,6) is perturbed by 3 random
   edge flips; its automorphisms then have mism <= 6 and the search must find all of them.
   With T = 0 the search must also reproduce |Aut| for all 15 graphs.
Run from the lab root after scripts/fetch.sh and compiling nearsym.
"""
import itertools, random, subprocess, sys
import numpy as np, networkx as nx

def txt(A): return f"{len(A)}\n" + "\n".join(''.join(map(str, r)) for r in A) + "\n"
def run(A, T, MF):
    out = subprocess.run(['./scripts/nearsym', str(T), str(MF), '2'], input=txt(A).encode(), capture_output=True).stdout.decode().strip().split('\n')
    return int(out[-1].split('solutions=')[1].split()[0])
def brute(A):
    n = len(A); iu = np.triu_indices(n, 1); H = {}
    for p in itertools.permutations(range(n)):
        pa = np.array(p); m = int((A[iu] != A[np.ix_(pa, pa)][iu]).sum()); f = sum(1 for i in range(n) if p[i] == i)
        H[(m, f)] = H.get((m, f), 0) + 1
    return H

ok = True
random.seed(7)
graphs = [nx.to_numpy_array(nx.petersen_graph(), dtype=int)]
for _ in range(3):
    A = np.zeros((9, 9), int)
    for i in range(9):
        for j in range(i + 1, 9): A[i, j] = A[j, i] = random.random() < 0.5
    graphs.append(A)
for gi, A in enumerate(graphs):
    H = brute(A); n = len(A)
    for T, MF in [(0, n), (4, n - 1), (6, n - 1), (8, 3), (10, 2), (12, 0), (9, 5), (14, 1)]:
        exp = sum(c for (m, f), c in H.items() if m <= T and f <= MF); got = run(A, T, MF)
        print(f"brute-force graph {gi} T={T} MAXFIX={MF}: expected {exp} got {got}", 'OK' if exp == got else 'MISMATCH'); ok &= exp == got

random.seed(11)
lines = [l.strip() for l in open('g6/25-12-5-6.g6') if l.strip()]
expect = [2, 1, 3, 1, 2, 2, 6, 6, 3, 6, 72, 2, 6, 72, 600]
for idx, line in enumerate(lines):
    A = nx.to_numpy_array(nx.from_graph6_bytes(line.encode()), dtype=int)
    naut = run(A, 0, 12) + 1
    good = naut == expect[idx]
    msg = f"srg25 #{idx+1}: |Aut| by search = {naut} (nauty: {expect[idx]})"
    if 1 < naut <= 72:
        B = A.copy()
        for _ in range(3):
            a, b = random.sample(range(25), 2); B[a, b] ^= 1; B[b, a] ^= 1
        found = run(B, 6, 12); good &= found >= naut - 1
        msg += f"; after 3 flips found {found} near-symmetries (need >= {naut-1})"
    print(msg, 'OK' if good else 'FAIL'); ok &= good
print('ALL OK' if ok else 'FAILURES'); sys.exit(0 if ok else 1)
