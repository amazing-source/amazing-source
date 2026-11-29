"""
Rank-character bound.  For an SRG with integral eigenvalues r > s and a prime p | r - s,
A - rI = A - sI (mod p) kills the reductions L_r, L_s of both eigenlattices, so
    rank_p(A - rI) <= 1 + dim(L_r cap L_s).
If H <= Aut(G) has order prime to p, L_r and L_s are GF(p)H-modules with the characters of E_r, E_s,
and isotypic components of different type intersect trivially:
    rank_p <= 1 + sum over irreducible GF(p)H-modules V of min(dim_V E_r, dim_V E_s).
Here H runs over cyclic p'-subgroups <sigma>; the bound reported is the minimum over the sigma tried.
usage: rankchar.py FAMILY [CAP]   -> results/rankchar_FAMILY.csv
"""
import sys, os, csv, cmath, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg, autgroup as ag, chartable as ct

def eig(n, k, lam, mu):
    t = lam - mu; d = math.isqrt(t * t + 4 * (k - mu))
    assert d * d == t * t + 4 * (k - mu)
    r, s = (t + d) // 2, (t - d) // 2
    mr = (-k - s * (n - 1)) // (r - s); ms = n - 1 - mr
    return r, s, mr, ms

def cyc_cosets(m, p):
    seen, out = set(), []
    for j in range(m):
        if j in seen: continue
        o, x = [], j
        while x not in o: o.append(x); x = (x * p) % m
        seen.update(o); out.append(o)
    return out

def bound_for(sig, A, p, n, k, r, s, mr, ms):
    order = 1; x = sig; ident = tuple(range(n))
    while x != ident: x = ag.mul(sig, x); order += 1
    while order % p == 0:                       # p'-part
        q = sig
        for _ in range(p - 1): q = ag.mul(sig, q)
        sig = q; order //= p
    if order == 1: return None
    pw = [ident]
    for _ in range(order - 1): pw.append(ag.mul(sig, pw[-1]))
    tr = []
    for i, q in enumerate(pw):
        if i == 0: tr.append((mr, ms)); continue
        f = sum(1 for v in range(n) if q[v] == v); a = sum(1 for v in range(n) if A[v, q[v]])
        Tr = (a - k - s * (f - 1)) / (r - s); tr.append((Tr, f - 1 - Tr))
    mult = []
    for j in range(order):
        z = [sum(tr[i][e] * cmath.exp(-2j * cmath.pi * i * j / order) for i in range(order)) / order for e in (0, 1)]
        mult.append((round(z[0].real), round(z[1].real)))
    b = 1
    for O in cyc_cosets(order, p):
        b += min(sum(mult[j][0] for j in O), sum(mult[j][1] for j in O))
    return b, order

def subgroup_bound(H, A, n, k, r, s, mr, ms):
    """1 + sum_chi chi(1) min(m_chi(E_r), m_chi(E_s)) for a p'-subgroup H given by its elements."""
    cls, where, reps, sizes, X = ct.char_table(H)
    tr_r, tr_s = [], []
    for g in reps:
        f = sum(1 for v in range(n) if g[v] == v)
        if f == n: tr_r.append(mr); tr_s.append(ms); continue
        a = sum(1 for v in range(n) if A[v, g[v]])
        T = (a - k - s * (f - 1)) / (r - s); tr_r.append(T); tr_s.append(f - 1 - T)
    mr_ = ct.multiplicities(X, sizes, tr_r, len(H)); ms_ = ct.multiplicities(X, sizes, tr_s, len(H))
    deg = X[:, where[tuple(range(n))]].real
    assert np.allclose(mr_, np.round(mr_), atol=1e-6) and np.allclose(ms_, np.round(ms_), atol=1e-6)
    return 1 + int(round(sum(d * min(a, b) for d, a, b in zip(deg, np.round(mr_), np.round(ms_)))))

def main():
    fam = sys.argv[1]; cap = int(sys.argv[2]) if len(sys.argv) > 2 else 30000
    n, k, lam, mu = map(int, fam.split('-'))
    r, s, mr, ms = eig(n, k, lam, mu)
    ps = [p for p in (2, 3, 5, 7, 11, 13) if (r - s) % p == 0]
    mats = tg.read_g6(os.path.join(tg.G6, fam + '.g6'))
    laws = {int(x['index']): x for x in csv.DictReader(open(os.path.join(tg.RES, f'laws_{fam}.csv')))}
    out = open(os.path.join(tg.RES, f'rankchar_{fam}.csv'), 'w', newline=''); w = csv.writer(out)
    w.writerow(['family', 'index', 'aut', 'p', 'rank', 'generic_max', 'bound', 'best_order', 'complete_group'])
    for gi, A in enumerate(mats, 1):
        aut = int(laws[gi]['aut'])
        gens = ag.generators(A) if aut > 1 else []
        els, full = ag.elements(gens, n, cap) if gens else ([], True)
        for p in ps:
            gm = 1 + min(mr, ms) - (1 if (k - r) % p == 0 else 0)
            best, bo = 1 + min(mr, ms), 1
            seen = set()
            for sig in els:
                res = bound_for(sig, A.astype(int), p, n, k, r, s, mr, ms)
                if res and res[0] < best: best, bo = res
            if full and len(els) > 1:
                cands = [els] + [[g for g in els if g[x] == x] for x in range(n)]
                done = set()
                for H in cands:
                    key = frozenset(H)
                    if len(H) < 2 or len(H) % p == 0 or len(H) > 3000 or key in done: continue
                    done.add(key)
                    b = subgroup_bound(H, A.astype(int), n, k, r, s, mr, ms)
                    if b < best: best, bo = b, -len(H)
            w.writerow([fam, gi, aut, p, laws[gi][f'prank_{p}'], gm, best, bo, int(full)])
    out.close()

if __name__ == '__main__':
    main()
