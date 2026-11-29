"""
Exact symmetry statistics of a switching class (two-graph) Omega on n points with Seidel matrix S.
  Gamma = Aut(Omega) on points, from the Taylor double cover (dreadnaut).
  For p in Gamma: u_i u_j = S_{p(i)p(j)} S_ij, and the members fixed by p are the sign vectors with
  s_{p(i)} = u_i s_i (or with -u): an affine subspace with 2^{cycles} sign vectors when consistent.
  Exact number of members (graphs, s ~ -s) with a non-trivial automorphism = size of the union of
  the fixed sets of the prime-order elements.  Regular members: sign vectors with S s = rho s.
"""
import sys, os, itertools, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import autgroup as ag

def taylor_group(S):
    n = len(S); N = 2 * n; A = np.zeros((N, N), dtype=np.uint8)
    for i in range(n):
        for j in range(n):
            if i == j: continue
            for e in (0, 1):
                for d in (0, 1):
                    if S[i, j] * (1 if e == d else -1) == 1: A[2 * i + e, 2 * j + d] = 1
    gens = ag.generators(A)
    pts = [tuple(g[2 * i] // 2 for i in range(n)) for g in gens]
    return [p for p in pts if p != tuple(range(n))]

def twist(S, p):
    n = len(S); u = np.ones(n, int)
    for j in range(1, n): u[j] = S[p[0], p[j]] * S[0, j]
    ok = all(S[p[i], p[j]] * S[i, j] == u[i] * u[j] for i in range(n) for j in range(i + 1, n))
    return u if ok else None

def cycles(p):
    n = len(p); seen = [False] * n; out = []
    for i in range(n):
        if seen[i]: continue
        c = []; j = i
        while not seen[j]: seen[j] = True; c.append(j); j = p[j]
        out.append(c)
    return out

def fixed_vectors(S, p):
    """all sign vectors (as bitmasks, bit i = s_i is -1, normalised s_0=+1) of members fixed by p"""
    n = len(S); u0 = twist(S, p)
    if u0 is None: return np.zeros(0, dtype=np.int64)
    out = []
    for u in (u0, -u0):
        cyc = cycles(p); base = np.zeros(n, int); ok = True
        for c in cyc:
            sign = 1
            for idx, v in enumerate(c):
                base[v] = sign; sign *= u[v]
            if sign != 1: ok = False; break
        if not ok: continue
        c_n = len(cyc); combos = np.array(list(itertools.product([0, 1], repeat=c_n)), dtype=np.int64) if c_n <= 22 else None
        cyc_of = np.zeros(n, int)
        for ci, c in enumerate(cyc):
            for v in c: cyc_of[v] = ci
        neg = (base < 0).astype(np.int64)
        bits = combos[:, cyc_of] ^ neg[None, :]
        masks = (bits << np.arange(n, dtype=np.int64)[None, :]).sum(1)
        flip = (masks & 1) == 1
        masks[flip] ^= (1 << n) - 1
        out.append(masks)
    return np.unique(np.concatenate(out)) if out else np.zeros(0, dtype=np.int64)

def regular_members(S, rho):
    n = len(S); Sf = S.astype(np.float32); count = 0; found = []
    for hi in range(1 << (n - 1 - 20)):
        lo = np.arange(1 << 20, dtype=np.int64); masks = (lo | (hi << 20)) << 1   # s_0 = +1
        bits = ((masks[:, None] >> np.arange(n)) & 1).astype(np.float32)
        s = 1 - 2 * bits
        res = s @ Sf.T - rho * s
        good = np.all(np.abs(res) < 0.5, axis=1)
        count += int(good.sum()); found.extend(masks[good].tolist())
    return count, found

def act(p, u, s):
    t = np.zeros(len(s), int)
    for i in range(len(s)): t[p[i]] = u[i] * s[i]
    return t

def norm(s): return tuple(s if s[0] == 1 else -s)

def main():
    """The four regular two-graphs on 26 points (descendants 2, 3, 10, 15 of (25,12,5,6) with the
    deleted point restored): group, exact number of symmetric members, regular members and orbits."""
    import csv, twograph as tg
    mats = tg.read_g6(os.path.join(tg.G6, '25-12-5-6.g6')); n = 26; rows = []
    for base, name in ((2, 'T26.1'), (3, 'T26.2'), (10, 'T26.3'), (15, 'T26.4')):
        A = mats[base - 1].astype(int); S = np.ones((n, n), int) - np.eye(n, dtype=int)
        S[1:, 1:] = 1 - np.eye(n - 1, dtype=int) - 2 * A
        els, _ = ag.elements(taylor_group(S), n, 200000); ident = tuple(range(n))
        masks = []
        for p in els:
            if p == ident: continue
            o, x = 1, p
            while x != ident: x = ag.mul(p, x); o += 1
            if any(o % d == 0 for d in range(2, o)): continue
            fv = fixed_vectors(S, p)
            if len(fv): masks.append(fv)
        sym = len(np.unique(np.concatenate(masks))) if masks else 0
        tw = {p: twist(S, p) for p in els}
        cnt, found = regular_members(S, 5)
        members = [norm(np.array([-1 if (m >> i) & 1 else 1 for i in range(n)])) for m in found]
        seen, orbits = set(), []
        for s in members:
            if s in seen: continue
            orb = {norm(act(p, tw[p], np.array(s))) for p in els}; seen |= orb; orbits.append(len(orb))
        porb, seenp = [], set()
        for x in range(n):
            if x in seenp: continue
            orb = {p[x] for p in els}; seenp |= orb; porb.append(len(orb))
        rows.append([name, len(els), 2 ** (n - 1), sym, f'{sym / 2 ** (n - 1):.6f}', ' '.join(map(str, sorted(porb))),
                     sum(o == len(els) for o in porb), len(members), ' '.join(map(str, sorted(orbits))), sum(o == len(els) for o in orbits)])
        print(rows[-1], flush=True)
    with open(os.path.join(tg.RES, 'switchclass26.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['two_graph', 'aut', 'members', 'symmetric_members', 'fraction', 'point_orbits', 'regular_point_orbits',
                                       'regular_members_degree10', 'orbits_on_them', 'regular_orbits_on_them']); w.writerows(rows)

if __name__ == '__main__':
    main()
