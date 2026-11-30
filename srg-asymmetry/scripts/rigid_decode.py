"""Column-wise unique decoding of an srg from its p-ary code (FOUR_VERTEX.md section 9.10).
For adjacency A, theta = r mod p and C = im(A - theta I) over F_p, list for vertex v all 0/1 vectors b
with b_v = 0, weight k and b - A[:,v] in C (meet in the middle over the n - 1 other coordinates).
Usage: rigid_decode.py file.g6 p theta [vertices] [graph indices]
"""

from collections import defaultdict
import sys, gzip, itertools, numpy as np, networkx as nx
def load(path):
    op = gzip.open if path.endswith('.gz') else open
    return [nx.to_numpy_array(nx.from_graph6_bytes(l.strip().encode() if isinstance(l, str) else l.strip()), dtype=np.int64) for l in op(path, 'rt') if l.strip()]
def nullspace_mod(M, p):
    M = M.copy() % p; rows, cols = M.shape; piv = []; r = 0
    for c in range(cols):
        nz = [i for i in range(r, rows) if M[i, c]]
        if not nz: continue
        i = nz[0]; M[[r, i]] = M[[i, r]]; M[r] = (M[r] * pow(int(M[r, c]), -1, p)) % p
        for i2 in range(rows):
            if i2 != r and M[i2, c]: M[i2] = (M[i2] - M[i2, c] * M[r]) % p
        piv.append(c); r += 1
        if r == rows: break
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for f in free:
        v = np.zeros(cols, dtype=np.int64); v[f] = 1
        for i, c in enumerate(piv): v[c] = (-M[i, f]) % p
        basis.append(v)
    return np.array(basis, dtype=np.int64), len(piv)
def check(A, p, theta, vertices):
    n = len(A); k = int(A[0].sum())
    M = (A - theta * np.eye(n, dtype=np.int64)) % p
    H, rank = nullspace_mod(M.T, p)          # H: basis of C^perp (C = column space of M; M symmetric)
    out = []
    for v in vertices:
        others = [i for i in range(n) if i != v]
        Hc = H[:, others] % p; target = (H @ A[:, v]) % p
        sols = []
        for comb in itertools.combinations(range(n - 1), k):
            if not ((Hc[:, comb].sum(axis=1) - target) % p).any():
                b = np.zeros(n, dtype=np.int64); b[[others[c] for c in comb]] = 1; sols.append(b)
        kinds = []
        for b in sols:
            if (b == A[:, v]).all(): kinds.append('same')
            elif (b + A[:, v] == 1 - np.eye(n, dtype=np.int64)[v]).all(): kinds.append('complement')
            else: kinds.append('other')
        out.append((v, len(sols), kinds.count('other')))
    return rank, out
def half_table(Hcols, p, base):
    m = Hcols.shape[1]; table = defaultdict(list)
    syn = np.zeros((1 << m, Hcols.shape[0]), dtype=np.int64); wt = np.zeros(1 << m, dtype=np.int64)
    for i in range(m):
        step = 1 << i
        syn[step:2 * step] = (syn[:step] + Hcols[:, i]) % p; wt[step:2 * step] = wt[:step] + 1
    keys = syn @ base
    return keys, wt
def decode_vertex(A, H, p, v):
    n = len(A); k = int(A[:, v].sum()); others = [i for i in range(n) if i != v]
    Hc = H[:, others] % p; target = (H @ A[:, v]) % p; m = len(others) // 2
    base = np.array([p ** i for i in range(H.shape[0])], dtype=object).astype(np.int64) if p ** H.shape[0] < 2**62 else None
    if base is None:
        rng = np.random.default_rng(0); base = rng.integers(1, 2**61, size=H.shape[0], dtype=np.int64)
    kL, wL = half_table(Hc[:, :m], p, base); kR, wR = half_table(Hc[:, m:], p, base)
    # need synL + synR = target: compare keys of (target - synL) with synR, done via recomputing syndromes
    synL = None
    # build dict for R: (weight, key) -> list of masks
    dR = defaultdict(list)
    for mask in range(len(kR)): dR[(int(wR[mask]), int(kR[mask]))].append(mask)
    # syndromes of L, to form target - synL
    mL = m; SL = np.zeros((1 << mL, H.shape[0]), dtype=np.int64)
    for i in range(mL):
        step = 1 << i; SL[step:2 * step] = (SL[:step] + Hc[:, i]) % p
    need = ((target[None, :] - SL) % p) @ base
    sols = []
    for mask in range(1 << mL):
        w = int(wL[mask])
        if w > k: continue
        for rmask in dR.get((k - w, int(need[mask])), []):
            b = np.zeros(n, dtype=np.int64)
            sel = [others[i] for i in range(mL) if mask >> i & 1] + [others[m + i] for i in range(len(others) - m) if rmask >> i & 1]
            b[sel] = 1
            M = (H @ (b - A[:, v])) % p
            if not M.any(): sols.append(b)
    kinds = {'same': 0, 'complement': 0, 'other': 0}
    for b in sols:
        if (b == A[:, v]).all(): kinds['same'] += 1
        elif (b + A[:, v] == 1 - np.eye(n, dtype=np.int64)[v]).all(): kinds['complement'] += 1
        else: kinds['other'] += 1
    return kinds
if __name__ == '__main__':
    path, p, theta = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); nv = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    which = [int(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 else None
    summary = defaultdict(int)
    for gi, A in enumerate(load(path)):
        if which and gi + 1 not in which: continue
        n = len(A); M = (A - (theta % p) * np.eye(n, dtype=np.int64)) % p
        H, rank = nullspace_mod(M.T, p)
        res = [decode_vertex(A, H, p, v) for v in range(nv)]
        others = sum(r['other'] for r in res); comp = sum(r['complement'] for r in res)
        summary[(others > 0, comp > 0)] += 1
        if others or len(which or []) : print(f'#{gi+1}: rank {rank}; {res}')
    print(f'{path.split("/")[-1]} p={p}: graphs by (other decodings exist, complement decodes) over first {nv} vertices: {dict(summary)}')
