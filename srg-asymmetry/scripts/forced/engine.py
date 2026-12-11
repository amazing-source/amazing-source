# Exact pattern counts in every srg(1+2N^2, 2N, 1, 2) from the Bose-Mesner algebra span{I, A, J}.
#   hom(F, G): eliminate vertices of degree <= 2 (series = matrix product, parallel = Hadamard product);
#   when stuck, split a labelled edge aI + bA + cJ into identify / edge / no-edge; a stuck graph with
#   only plain edges that contains K4 has hom = 0 (G has no K4). Any other stuck graph raises Stuck:
#   that pattern's count is not determined by the algebra (a free parameter).
#   inj(C_L, G) = sum over set partitions pi of mu(pi) * hom(C_L / pi, G);  c_L = inj / (2L).
import sys
from itertools import combinations
from math import factorial

class Stuck(Exception):
    pass

def make(N):
    n, k = 1 + 2*N*N, 2*N
    def mul(x, y):
        a = x[0]*y[0] + x[1]*y[1]*(k-2)
        b = x[0]*y[1] + x[1]*y[0] - x[1]*y[1]
        c = x[0]*y[2] + x[2]*y[0] + 2*x[1]*y[1] + (x[1]*y[2] + x[2]*y[1])*k + x[2]*y[2]*n
        return (a, b, c)
    def had(x, y):
        d1, e1, f1 = x[0]+x[2], x[1]+x[2], x[2]
        d2, e2, f2 = y[0]+y[2], y[1]+y[2], y[2]
        c = f1*f2
        return (d1*d2 - c, e1*e2 - c, c)
    def rowsum(x):
        return x[0] + k*x[1] + n*x[2]
    PLAIN = (0, 1, 0)
    def add_edge(E, u, v, lab):
        key = (u, v) if u < v else (v, u)
        E[key] = had(E[key], lab) if key in E else lab
    def has_k4(V, E):
        adj = {v: set() for v in V}
        for (u, v) in E:
            adj[u].add(v); adj[v].add(u)
        for a in V:
            for b, c, d in combinations(sorted(adj[a]), 3):
                if c in adj[b] and d in adj[b] and d in adj[c]:
                    return True
        return False
    def hom(V, E):
        V = set(V); E = dict(E); scal = 1
        while True:
            for key in [key for key, lab in E.items() if lab[0] == 0 and lab[1] == 0]:
                scal *= E.pop(key)[2]            # pure J label: a constant factor
            if scal == 0:
                return 0
            deg = {v: 0 for v in V}
            for (u, v) in E:
                deg[u] += 1; deg[v] += 1
            iso = [v for v in V if deg[v] == 0]
            if iso:
                for v in iso:
                    V.remove(v); scal *= n
                continue
            if not V:
                return scal
            w = next((v for v in V if deg[v] == 1), None)
            if w is not None:
                key = next(key for key in E if w in key)
                scal *= rowsum(E.pop(key)); V.remove(w)
                continue
            w = next((v for v in V if deg[v] == 2), None)
            if w is not None:
                keys = [key for key in E if w in key]
                (k1, k2) = keys
                u = k1[0] if k1[1] == w else k1[1]
                v = k2[0] if k2[1] == w else k2[1]
                X, Y = E.pop(k1), E.pop(k2); V.remove(w)
                add_edge(E, u, v, mul(X, Y))
                continue
            # stuck: every vertex has degree >= 3
            key = next((key for key, lab in E.items() if lab != PLAIN), None)
            if key is None:
                if has_k4(V, E):
                    return 0
                # diamond rule: an edge uv with two plain common neighbours x, y. Every homomorphism into G
                # sends x and y to the unique common neighbour of f(u) ~ f(v) (lambda = 1), so identify them.
                nb = {w: set() for w in V}
                for (p, q) in E:
                    nb[p].add(q); nb[q].add(p)
                for (p, q) in sorted(E):
                    cn = sorted(nb[p] & nb[q])
                    if len(cn) >= 2:
                        x, y = cn[0], cn[1]
                        E2 = {}
                        for (s, t), lab in E.items():
                            s2, t2 = (x if s == y else s), (x if t == y else t)
                            if s2 == t2:
                                return 0      # x ~ y would give a K4, already excluded; defensive
                            add_edge(E2, s2, t2, lab)
                        return scal * hom(V - {y}, E2)
                raise Stuck((sorted(V), sorted(E)))
            (u, v) = key; a, b, c = E[key]
            total = 0
            if a:   # identify v into u
                E2 = {};
                for (x, y), lab in E.items():
                    if (x, y) == key: continue
                    x2, y2 = (u if x == v else x), (u if y == v else y)
                    add_edge(E2, x2, y2, lab)
                total += a * hom(V - {v}, E2)
            if b:
                E2 = dict(E); E2[key] = PLAIN
                total += b * hom(V, E2)
            if c:
                E2 = dict(E); del E2[key]
                total += c * hom(V, E2)
            return scal * total
    return n, k, hom

def set_partitions_rgs(L):
    # restricted growth strings with no two cyclically adjacent positions in one block
    s = [0]*L
    def rec(i, m):
        if i == L:
            if s[L-1] != s[0]:
                yield list(s)
            return
        for b in range(m + 1):
            if b != s[i-1]:
                s[i] = b
                yield from rec(i + 1, max(m, b + 1) if b == m else m)
    s[0] = 0
    yield from rec(1, 1)

def cycles(N, L):
    n, k, hom = make(N)
    total = 0
    for rgs in set_partitions_rgs(L):
        nb = max(rgs) + 1
        sizes = [rgs.count(b) for b in range(nb)]
        mu = 1
        for s in sizes:
            mu *= (-1)**(s-1) * factorial(s-1)
        E = {}
        for i in range(L):
            u, v = rgs[i], rgs[(i+1) % L]
            key = (u, v) if u < v else (v, u)
            E[key] = (0, 1, 0)
        total += mu * hom(range(nb), E)
    assert total % (2*L) == 0
    return total // (2*L)

if __name__ == "__main__":
    Lmax = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    for N in (2, 11, 7):
        out = []
        for L in range(3, Lmax + 1):
            try:
                out.append(f"c{L}={cycles(N, L):,}")
            except Stuck as e:
                out.append(f"c{L}=STUCK on {e}")
                break
        print(f"N={N:2d} n={1+2*N*N}: " + "  ".join(out), flush=True)
