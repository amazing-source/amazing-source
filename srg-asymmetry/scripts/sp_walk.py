"""Random walk through 4-vertex-condition graphs obtained from the symplectic graph Sp(2m,2) by
generator swaps (the Wang-Qiu-Hu switching used by Brouwer, Ihringer and Kantor).

Vertices: nonzero vectors of F_2^(2m); x ~ y iff B(x,y) = 0.  A move is (W, H1, H2): W a maximal totally
isotropic subspace of the ORIGINAL symplectic space that is still a clique in the current graph and such
that the trace N(v) & W of every outside vertex v is (the nonzero part of) a hyperplane of W, every
hyperplane occurring 2^m times; H1, H2 two hyperplanes; the vertices with trace H1 get trace H2 and vice
versa.  A move is accepted only if the new graph satisfies the 4-vertex condition.

Question tested: does the automorphism group inherited along such walks ever become trivial?
usage: sp_walk.py m steps seed [maxtries]
"""
import sys, os, itertools, random, time, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg

def setup(m):
    n = 2 ** (2 * m) - 1
    vecs = list(range(1, n + 1))
    def B(x, y):
        s = 0
        for i in range(m):
            a = (x >> (2 * i)) & 3; b = (y >> (2 * i)) & 3
            s ^= ((a & 1) & (b >> 1)) ^ ((a >> 1) & (b & 1))
        return s
    G = np.zeros((n + 1, n + 1), dtype=np.uint8)
    for x in range(1, n + 1):
        for y in range(x + 1, n + 1):
            G[x, y] = G[y, x] = B(x, y)
    A = (1 - G[1:, 1:]).astype(np.uint8); np.fill_diagonal(A, 0)
    # maximal totally isotropic subspaces, as frozensets of nonzero vectors
    def span(basis):
        S = {0}
        for b in basis: S |= {s ^ b for s in S}
        return S
    gens = set(); frontier = {frozenset([0, v]) for v in vecs}
    for d in range(1, m):
        new = set()
        for S in frontier:
            for v in vecs:
                if v in S or any(G[v, s] for s in S if s): continue
                new.add(frozenset(S | {s ^ v for s in S}))
        frontier = new
    gens = [tuple(sorted(s for s in S if s)) for S in frontier]
    return n, A, gens

def hyperplanes(W):
    """hyperplanes of the subspace W (given as its nonzero vectors): kernels of nonzero functionals."""
    Wl = list(W); basis = []
    S = {0}
    for v in Wl:
        if v not in S:
            basis.append(v); S |= {s ^ v for s in S}
    m = len(basis)
    coords = {}
    for c in range(1, 2 ** m):
        v = 0
        for i in range(m):
            if c >> i & 1: v ^= basis[i]
        coords[v] = c
    hs = []
    for f in range(1, 2 ** m):
        hs.append(frozenset(v for v in Wl if bin(coords[v] & f).count('1') % 2 == 0))
    return hs

def valid_traces(A, W, hs):
    idx = np.array([w - 1 for w in W]); n = len(A)
    sub = A[np.ix_(idx, idx)]
    if sub.sum() != len(W) * (len(W) - 1): return None
    inW = np.zeros(n, bool); inW[idx] = True
    hmask = {}
    for j, h in enumerate(hs):
        key = sum(1 << W.index(v) for v in h); hmask[key] = j
    rows = A[:, idx].astype(np.int64) @ (1 << np.arange(len(W), dtype=np.int64))
    cls = collections.defaultdict(list)
    for v in np.nonzero(~inW)[0]:
        j = hmask.get(int(rows[v]))
        if j is None: return None
        cls[j].append(v)
    if len(cls) != len(hs) or len({len(c) for c in cls.values()}) != 1: return None
    return cls

def eps_ok(A):
    n = len(A); Af = A.astype(np.float32); ea = set(); en = set()
    for x in range(n):
        nb = np.nonzero(A[x])[0]
        C = Af[:, nb]; M = C @ Af[np.ix_(nb, nb)]
        e = np.rint((M * C).sum(1) / 2).astype(np.int64)
        e[x] = -1
        ea |= set(e[A[x] == 1].tolist()); en |= set(e[(A[x] == 0)].tolist()) - {-1}
        if len(ea) > 1 or len(en) > 1: return False, None
    return True, (ea.pop(), en.pop())

def is_srg(A):
    n = len(A); k = int(A[0].sum()); A2 = A.astype(np.int64) @ A.astype(np.int64)
    lam = set(A2[A == 1].tolist()); off = (A == 0) & ~np.eye(n, dtype=bool)
    mu = set(A2[off].tolist())
    return len(set(A.sum(1).tolist())) == 1 and len(lam) == 1 and len(mu) == 1

def main():
    m, steps, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    maxtries = int(sys.argv[4]) if len(sys.argv) > 4 else 400
    rng = random.Random(seed)
    n, A, gens = setup(m)
    print(f'Sp({2*m},2): n={n}, {len(gens)} generators', flush=True)
    H = {W: hyperplanes(W) for W in gens}
    ok, ab = eps_ok(A); assert ok and is_srg(A)
    seen = {}
    cur = A.copy(); best = None
    for step in range(steps):
        t0 = time.time(); tries = 0; moved = False
        order = gens[:]; rng.shuffle(order)
        for W in order:
            cls = valid_traces(cur, W, H[W])
            if cls is None: continue
            pairs = list(itertools.combinations(range(len(H[W])), 2)); rng.shuffle(pairs)
            for j1, j2 in pairs[:6]:
                tries += 1
                h1, h2 = H[W][j1], H[W][j2]
                X = [v - 1 for v in (h1 ^ h2)]
                Bm = cur.copy()
                for v in cls[j1] + cls[j2]:
                    Bm[v, X] ^= 1; Bm[X, v] ^= 1
                ok, ab = eps_ok(Bm)
                if ok:
                    assert is_srg(Bm)
                    cur = Bm; moved = True; break
                if tries >= maxtries: break
            if moved or tries >= maxtries: break
        if not moved:
            print(f'step {step}: no 4VC move found in {tries} tries; stopping', flush=True); break
        g6 = tg.to_g6(cur)
        (order_, orbits), = tg.dreadnaut_groups([cur])
        c = tg.labelg([g6])[0]
        new = c not in seen; seen.setdefault(c, (order_, orbits, ab))
        if best is None or order_ < best[0]: best = (order_, orbits, g6)
        print(f'step {step}: tries {tries}, |Aut|={order_}, orbits={orbits}, alpha,beta={ab}, '
              f'{"new" if new else "seen"} ({len(seen)} classes), {time.time()-t0:.1f}s', flush=True)
        if order_ == 1:
            print('ASYMMETRIC 4VC GRAPH FOUND'); print(g6); break
    print('smallest group seen:', best[:2])
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'fourvc', f'sp{2*m}_walk_seed{seed}_min.g6')
    open(out, 'w').write(best[2] + '\n')

if __name__ == '__main__':
    main()
