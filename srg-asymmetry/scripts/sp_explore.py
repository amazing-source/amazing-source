"""Prioritised exploration of the 4-vertex-condition graphs reachable from Sp(2m,2) by WQH switchings.

Moves: for every maximal clique C of size 2^m - 1 such that the traces N(v) & C of the outside vertices are
the blocks of a symmetric 2-(2^m - 1, 2^(m-1) - 1, 2^(m-2) - 1) design, each block occurring 2^m times,
and every pair of blocks H1, H2: complement the adjacency between (H1 ^ H2) and the vertices whose trace
is H1 or H2.  (Every other vertex meets H1 \\ H2 and H2 \\ H1 equally often, so this is a Wang-Qiu-Hu
switching and the spectrum is preserved.)  Only results with the 4-vertex condition are kept.

The pool is expanded smallest automorphism group first.  Stops when a graph with trivial group appears,
or after MAXEXP expansions.
usage: sp_explore.py m maxexp seed [cap_moves_per_graph]
Output: work/sp{2m}_explore_seed{seed}.csv (canonical g6, |Aut|, orbits, depth)
"""
import sys, os, random, time, collections, itertools, heapq, csv
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg
from sp_walk import setup, eps_ok, is_srg

def max_cliques(A, size):
    """all cliques of the given size (the clique number here), via the C helper kcliques."""
    import subprocess
    n = len(A)
    inp = str(n) + '\n' + '\n'.join(''.join('1' if x else '0' for x in r) for r in A) + '\n'
    exe = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'kcliques')
    p = subprocess.run([exe, str(size)], input=inp.encode(), capture_output=True, check=True)
    return [list(map(int, l.split())) for l in p.stdout.decode().split('\n') if l.strip()]

def max_cliques_py(A, size):
    n = len(A)
    nb = [0] * n
    for i in range(n):
        for j in np.nonzero(A[i])[0]: nb[i] |= 1 << int(j)
    out = []
    def bits(x):
        while x:
            b = x & -x; yield b.bit_length() - 1; x ^= b
    def bk(R, rsize, P, X):
        if not P and not X:
            if rsize == size: out.append(R)
            return
        if rsize + bin(P).count('1') < size: return
        # pivot maximising |P & N(u)|
        u = max(bits(P | X), key=lambda w: bin(P & nb[w]).count('1'))
        for v in list(bits(P & ~nb[u])):
            bk(R | (1 << v), rsize + 1, P & nb[v], X & nb[v])
            P &= ~(1 << v); X |= 1 << v
    bk(0, 0, (1 << n) - 1, 0)
    return [[i for i in range(n) if R >> i & 1] for R in out]

def moves(A, m):
    n = len(A); size = 2 ** m - 1; blk = 2 ** (m - 1) - 1; lam = 2 ** (m - 2) - 1; mult = 2 ** m
    res = []
    for C in max_cliques(A, size):
        Cs = set(C); pos = {c: i for i, c in enumerate(C)}
        cls = collections.defaultdict(list); bad = False
        for v in range(n):
            if v in Cs: continue
            t = 0
            for c in C:
                if A[v, c]: t |= 1 << pos[c]
            if bin(t).count('1') != blk: bad = True; break
            cls[t].append(v)
        if bad or len(cls) != size or any(len(x) != mult for x in cls.values()): continue
        keys = list(cls)
        if any(bin(a & b).count('1') != lam for a, b in itertools.combinations(keys, 2)): continue
        for a, b in itertools.combinations(keys, 2):
            X = [C[i] for i in range(size) if (a ^ b) >> i & 1]
            res.append((cls[a] + cls[b], X))
    return res

def apply(A, mv):
    S, X = mv; B = A.copy()
    for v in S:
        B[v, X] ^= 1; B[X, v] ^= 1
    return B

def main():
    m, maxexp, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    cap = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 9
    rng = random.Random(seed)
    n, A0, _ = setup(m)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'fourvc', f'sp{2*m}_explore_seed{seed}.csv')
    c0 = tg.labelg([tg.to_g6(A0)])[0]
    (o0, orb0), = tg.dreadnaut_groups([A0])
    seen = {c0: (o0, orb0, 0)}
    heap = [(o0, rng.random(), c0)]; mats = {c0: A0}
    f = open(out, 'w', newline=''); w = csv.writer(f); w.writerow(['g6', 'aut', 'orbits', 'depth']); w.writerow([c0, o0, orb0, 0]); f.flush()
    exp = 0
    while heap and exp < maxexp:
        order, _, c = heapq.heappop(heap); A = mats.pop(c); depth = seen[c][2]
        t0 = time.time(); mv = moves(A, m); rng.shuffle(mv); mv = mv[:cap]
        tc = time.time() - t0
        good = []
        for x in mv:
            B = apply(A, x)
            ok, ab = eps_ok(B)
            if ok: good.append(B)
        new = []
        if good:
            canon = tg.labelg([tg.to_g6(B) for B in good])
            fresh = {}
            for B, cc in zip(good, canon):
                if cc not in seen and cc not in fresh: fresh[cc] = B
            if fresh:
                grp = tg.dreadnaut_groups(list(fresh.values()))
                for (cc, B), (o, orb) in zip(fresh.items(), grp):
                    assert is_srg(B)
                    seen[cc] = (o, orb, depth + 1); mats[cc] = B
                    heapq.heappush(heap, (o, rng.random(), cc)); new.append(o)
                    w.writerow([cc, o, orb, depth + 1])
                f.flush()
        exp += 1
        print(f'expansion {exp}: |Aut|={order} depth {depth}: {len(mv)} moves (cliques {tc:.0f}s), '
              f'{len(good)} keep 4VC, {len(new)} new {sorted(new)[:8]}; {len(seen)} classes, '
              f'smallest group {min(v[0] for v in seen.values())}, {time.time()-t0:.0f}s', flush=True)
        if any(o == 1 for o in new):
            print('ASYMMETRIC 4VC GRAPH FOUND'); break
    hist = collections.Counter(v[0] for v in seen.values())
    print('group order histogram:', sorted(hist.items()))

if __name__ == '__main__':
    main()
