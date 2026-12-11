# Engine with the prism count P as a symbolic unknown. Values are polynomials in P: dict {degree: coeff}.
import sys
from itertools import combinations
from math import factorial
sys.setrecursionlimit(10000)
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import engine as base
Stuck = base.Stuck

def padd(p, q, s=1):
    r = dict(p)
    for d, c in q.items(): r[d] = r.get(d, 0) + s*c
    return {d: c for d, c in r.items() if c}
def pscale(p, s): return {d: c*s for d, c in p.items() if c*s}
def pmul(p, q):
    r = {}
    for d1, c1 in p.items():
        for d2, c2 in q.items(): r[d1+d2] = r.get(d1+d2, 0) + c1*c2
    return {d: c for d, c in r.items() if c}

def set_partitions(items):
    items = list(items)
    if not items:
        yield []; return
    first, rest = items[0], items[1:]
    for part in set_partitions(rest):
        yield [[first]] + part
        for i in range(len(part)):
            yield part[:i] + [[first] + part[i]] + part[i+1:]

def make(N):
    n, k, _ = base.make(N)
    def mul(x, y):
        a = x[0]*y[0] + x[1]*y[1]*(k-2); b = x[0]*y[1] + x[1]*y[0] - x[1]*y[1]
        c = x[0]*y[2] + x[2]*y[0] + 2*x[1]*y[1] + (x[1]*y[2] + x[2]*y[1])*k + x[2]*y[2]*n
        return (a, b, c)
    def had(x, y):
        d1, e1, f1 = x[0]+x[2], x[1]+x[2], x[2]; d2, e2, f2 = y[0]+y[2], y[1]+y[2], y[2]; c = f1*f2
        return (d1*d2 - c, e1*e2 - c, c)
    def rowsum(x): return x[0] + k*x[1] + n*x[2]
    PLAIN = (0, 1, 0)
    def add_edge(E, u, v, lab):
        key = (u, v) if u < v else (v, u)
        E[key] = had(E[key], lab) if key in E else lab
    def is_prism(V, E):
        if len(V) != 6 or len(E) != 9: return False
        deg = {v: 0 for v in V}
        for (u, v) in E: deg[u] += 1; deg[v] += 1
        if any(d != 3 for d in deg.values()): return False
        tris = [t for t in combinations(sorted(V), 3) if all(tuple(sorted(e)) in E for e in combinations(t, 2))]
        return len(tris) == 2 and not set(tris[0]) & set(tris[1])
    def hom(V, E):
        V = set(V); E = dict(E); scal = 1
        while True:
            for key in [key for key, lab in E.items() if lab[0] == 0 and lab[1] == 0]:
                scal *= E.pop(key)[2]
            if scal == 0: return {}
            deg = {v: 0 for v in V}
            for (u, v) in E: deg[u] += 1; deg[v] += 1
            iso = [v for v in V if deg[v] == 0]
            if iso:
                for v in iso: V.remove(v); scal *= n
                continue
            if not V: return {0: scal}
            w = next((v for v in V if deg[v] == 1), None)
            if w is not None:
                key = next(key for key in E if w in key); scal *= rowsum(E.pop(key)); V.remove(w); continue
            w = next((v for v in V if deg[v] == 2), None)
            if w is not None:
                k1, k2 = [key for key in E if w in key]
                u = k1[0] if k1[1] == w else k1[1]; v = k2[0] if k2[1] == w else k2[1]
                X, Y = E.pop(k1), E.pop(k2); V.remove(w); add_edge(E, u, v, mul(X, Y)); continue
            key = next((key for key, lab in E.items() if lab != PLAIN), None)
            if key is None:
                if base_has_k4(V, E): return {}
                nb = {x: set() for x in V}
                for (p, q) in E: nb[p].add(q); nb[q].add(p)
                for (p, q) in sorted(E):
                    cn = sorted(nb[p] & nb[q])
                    if len(cn) >= 2:
                        x, y = cn[0], cn[1]; E2 = {}
                        for (s, t), lab in E.items():
                            s2, t2 = (x if s == y else s), (x if t == y else t)
                            if s2 == t2: return {}
                            add_edge(E2, s2, t2, lab)
                        return pscale(hom(V - {y}, E2), scal)
                # general rule: hom(F) = inj(F) - sum_{sigma != 0} mu(sigma) hom(F/sigma), with
                # inj(F) = 0 if F contains K_{2,3} (two vertices with 3 common neighbours: impossible in G),
                # inj(prism) = 12 P, otherwise the pattern is a new free parameter (Stuck).
                k23 = any(len(nb[p] & nb[q]) >= 3 for p, q in combinations(sorted(V), 2))
                if k23 or is_prism(V, E):
                    total = {} if k23 else {1: 12}
                    for part in set_partitions(sorted(V)):
                        if len(part) == len(V): continue
                        if any((min(a, b), max(a, b)) in E for blk in part for a, b in combinations(blk, 2)): continue
                        mu = 1
                        for blk in part: mu *= (-1)**(len(blk)-1) * factorial(len(blk)-1)
                        rep = {x: i for i, blk in enumerate(part) for x in blk}
                        E2 = {}
                        for (s, t), lab in E.items(): add_edge(E2, rep[s], rep[t], lab)
                        total = padd(total, pscale(hom(range(len(part)), E2), mu), -1)
                    return pscale(total, scal)
                raise Stuck((sorted(V), sorted(E)))
            (u, v) = key; a, b, c = E[key]; total = {}
            if a:
                E2 = {}
                for (x, y), lab in E.items():
                    if (x, y) == key: continue
                    add_edge(E2, (u if x == v else x), (u if y == v else y), lab)
                total = padd(total, pscale(hom(V - {v}, E2), a))
            if b:
                E2 = dict(E); E2[key] = PLAIN; total = padd(total, pscale(hom(V, E2), b))
            if c:
                E2 = dict(E); del E2[key]; total = padd(total, pscale(hom(V, E2), c))
            return pscale(total, scal)
    return n, k, hom

def base_has_k4(V, E):
    adj = {v: set() for v in V}
    for (u, v) in E: adj[u].add(v); adj[v].add(u)
    for a in V:
        for b, c, d in combinations(sorted(adj[a]), 3):
            if c in adj[b] and d in adj[b] and d in adj[c]: return True
    return False

def cycles(N, L):
    n, k, hom = make(N)
    total = {}
    for rgs in base.set_partitions_rgs(L):
        nb = max(rgs) + 1; mu = 1
        for b in range(nb):
            s = rgs.count(b); mu *= (-1)**(s-1) * factorial(s-1)
        E = {}
        for i in range(L):
            u, v = rgs[i], rgs[(i+1) % L]; E[(min(u, v), max(u, v))] = (0, 1, 0)
        total = padd(total, pscale(hom(range(nb), E), mu))
    return {d: c // (2*L) if c % (2*L) == 0 else c/(2*L) for d, c in total.items()}

def prism_hom(N):
    n, k, hom = make(N)
    E = {(0,1):(0,1,0),(0,2):(0,1,0),(1,2):(0,1,0),(3,4):(0,1,0),(3,5):(0,1,0),(4,5):(0,1,0),(0,3):(0,1,0),(1,4):(0,1,0),(2,5):(0,1,0)}
    return hom(range(6), E)

if __name__ == "__main__":
    for N in (2, 11, 7):
        print(f"N={N}: hom(prism) = {prism_hom(N)}", flush=True); print(f"     c12 = {cycles(N, 12)}", flush=True)
