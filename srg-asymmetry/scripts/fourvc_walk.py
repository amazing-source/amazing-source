"""
fourvc_walk.py [MAXGRAPHS [lines|gm4|both]]

Search for strongly regular graphs that satisfy the 4-vertex condition and have a small (ideally
trivial) automorphism group, among the graphs reachable from the symplectic graph Sp(6,2)
(63 vertices, parameters (63,30,13,15)) by "line swaps":

  take a 7-clique C such that every vertex outside C has exactly 3 neighbours in C and these
  3-sets are the 7 lines of a Fano plane on C, each occurring 8 times; pick two lines H1, H2 and
  exchange the roles of H1 \\ H2 and H2 \\ H1 for the 16 outside vertices whose trace is H1 or H2.

This is the Wang-Qiu-Hu switching of Brouwer, Ihringer and Kantor (arXiv 2107.00076, section 7)
iterated over all cliques that have the required shape in the current graph.  Only graphs that
satisfy the 4-vertex condition are kept and expanded (breadth first, up to isomorphism).

With gm4 the moves are all Godsil-McKay switchings on 4-sets instead (both: the union).

Output: results/fourvc_walk_MODE.csv   (index, depth, parent, |Aut|, orbits, alpha, beta, g6)
"""
import sys, os, itertools, collections, subprocess, csv
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg

N = 63

def sp62():
    vecs = [v for v in itertools.product([0, 1], repeat=6) if any(v)]
    def B(x, y): return (x[0]*y[1] + x[1]*y[0] + x[2]*y[3] + x[3]*y[2] + x[4]*y[5] + x[5]*y[4]) % 2
    A = np.zeros((N, N), dtype=np.uint8)
    for i, x in enumerate(vecs):
        for j, y in enumerate(vecs):
            if i != j and B(x, y) == 0: A[i, j] = 1
    return A

def eps_matrix(A):
    Af = A.astype(np.float32); E = np.zeros((N, N), dtype=np.int64)
    for x in range(N):
        C = Af * Af[x]                      # row y: common neighbours of x and y
        E[x] = np.rint(((C @ Af) * C).sum(1) / 2).astype(np.int64)
    return E

def four_vc(A):
    E = eps_matrix(A); I = np.eye(N, dtype=bool); Ab = A.astype(bool)
    a = set(E[Ab].tolist()); b = set(E[~Ab & ~I].tolist())
    return (len(a) == 1 and len(b) == 1), (min(a), min(b))

def is_srg(A, k=30, lam=13, mu=15):
    A = A.astype(np.int64); A2 = A @ A; I = np.eye(N, dtype=np.int64)
    return np.array_equal(A2, k * I + lam * A + mu * (1 - I - A))

def delsarte_cliques(A):
    """7-cliques C with every outside vertex adjacent to exactly 3 vertices of C."""
    adj = [int(''.join('1' if A[i, j] else '0' for j in range(N - 1, -1, -1)), 2) for i in range(N)]
    out = []
    def rec(clique, cand):
        if len(clique) == 7:
            mask = 0
            for v in clique: mask |= 1 << v
            if all(bin(adj[w] & mask).count('1') == 3 for w in range(N) if not (mask >> w) & 1):
                out.append(tuple(clique))
            return
        if len(clique) + bin(cand).count('1') < 7: return
        c = cand
        while c:
            v = (c & -c).bit_length() - 1; c &= c - 1
            rec(clique + [v], cand & adj[v] & ~((1 << (v + 1)) - 1))
    rec([], (1 << N) - 1)
    return out

def line_swaps(A):
    """All graphs obtained from A by one line swap at a clique with Fano traces."""
    res = []
    for C in delsarte_cliques(A):
        Cs = set(C); traces = collections.defaultdict(list)
        for w in range(N):
            if w in Cs: continue
            traces[tuple(c for c in C if A[w, c])].append(w)
        lines = list(traces)
        if len(lines) != 7 or any(len(v) != 8 for v in traces.values()): continue
        if any(len(set(a) & set(b)) != 1 for a, b in itertools.combinations(lines, 2)): continue
        for H1, H2 in itertools.combinations(lines, 2):
            X1 = [c for c in H1 if c not in H2]; X2 = [c for c in H2 if c not in H1]
            Bm = A.copy()
            for w in traces[H1] + traces[H2]:
                for c in X1 + X2:
                    Bm[w, c] ^= 1; Bm[c, w] ^= 1
            res.append(Bm)
    return res

def gm4_switches(A):
    """Godsil-McKay switching on every 4-set C that induces a regular graph and meets every
    outside neighbourhood in 0, 2 or 4 vertices: complement the adjacencies between C and the
    vertices with exactly 2 neighbours in C."""
    import laws
    res = []
    Ai = A.astype(np.int64)
    for X in laws.even_4sets(A):
        X = list(X); sub = Ai[np.ix_(X, X)].sum(1)
        if len(set(sub.tolist())) != 1: continue
        cnt = Ai[:, X].sum(1); inX = np.zeros(N, dtype=bool); inX[X] = True
        sw = np.nonzero((cnt == 2) & ~inX)[0]
        if len(sw) == 0: continue
        Bm = A.copy()
        for w in sw:
            for c in X:
                Bm[w, c] ^= 1; Bm[c, w] ^= 1
        res.append(Bm)
    return res

def main():
    global line_swaps
    cap = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    mode = sys.argv[2] if len(sys.argv) > 2 else 'lines'
    if mode == 'gm4': line_swaps = gm4_switches
    elif mode == 'both':
        ls = line_swaps
        line_swaps = lambda A: ls(A) + gm4_switches(A)
    A0 = sp62(); assert is_srg(A0)
    ok, ab = four_vc(A0); assert ok
    c0 = tg.labelg([tg.to_g6(A0)])[0]
    seen = {c0: 0}; mats = [A0]; depth = [0]; parent = [-1]; albe = [ab]
    queue = collections.deque([0]); checked = 0
    while queue and len(mats) < cap:
        i = queue.popleft()
        cands = line_swaps(mats[i]); good = []
        for Bm in cands:
            checked += 1
            ok, ab = four_vc(Bm)
            if ok:
                if not is_srg(Bm): print('WARNING: not strongly regular'); continue
                good.append((Bm, ab))
        if good:
            canon = tg.labelg([tg.to_g6(Bm) for Bm, _ in good])
            for (Bm, ab), c in zip(good, canon):
                if c not in seen:
                    seen[c] = len(mats); mats.append(Bm); depth.append(depth[i] + 1); parent.append(i); albe.append(ab)
                    queue.append(len(mats) - 1)
        print(f'expanded {i} (depth {depth[i]}): {len(cands)} swaps, {len(good)} with the 4-vertex condition; '
              f'{len(mats)} graphs known, queue {len(queue)}, swaps checked {checked}', flush=True)
    grp = tg.dreadnaut_groups(mats)
    canon = {v: k for k, v in seen.items()}
    with open(os.path.join(tg.RES, f'fourvc_walk_{mode}.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['index', 'depth', 'parent', 'aut', 'orbits', 'alpha', 'beta', 'g6'])
        for j in range(len(mats)):
            w.writerow([j, depth[j], parent[j], grp[j][0], grp[j][1], albe[j][0], albe[j][1], canon[j]])
    hist = collections.Counter(g[0] for g in grp)
    print('finished' if not queue else 'stopped at the cap', '-', len(mats), 'graphs with the 4-vertex condition')
    print('group sizes:', sorted(hist.items()))

if __name__ == '__main__':
    main()
