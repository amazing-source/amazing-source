"""THREE_AND_SEVEN.md, section 2: srg(243,22,1,2) graphs.

Builds the Berlekamp-van Lint-Seidel graph from the ternary Golay code and, for it and for any edge
lists given on the command line (one "u w" pair per line, read as data), reports:
- the srg parameters (checked on every pair);
- the number of 3x3 grids, total and per vertex;
- the number of flags (x, a) whose transport is not flat (a flat transport sends the two points of each
  line through x to the two points of one line through a), total and per vertex;
- whether the graph has a regular spread (equitable partition into 81 lines) and an equitable partition
  into 27 grids, by exact SAT (pysat); every partition found is re-checked and its quotient computed;
- for the grid partition found: the number t of lines meeting each triple of grids.

A graph whose per-vertex counts are not constant is not vertex-transitive.

Run: python3 -I scripts/three_seven_243.py [edge files ...]
"""
import itertools
import sys
from collections import Counter

import numpy as np
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver


def gf3_nullspace(rows, n):
    M = [list(r) for r in rows]
    piv, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c] % 3), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 if M[r][c] % 3 == 1 else 2
        M[r] = [(x * inv) % 3 for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % 3:
                f = M[i][c]
                M[i] = [(a - f * b) % 3 for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    basis = []
    for fc in [c for c in range(n) if c not in piv]:
        v = [0] * n
        v[fc] = 1
        for i, c in enumerate(piv):
            v[c] = (-M[i][fc]) % 3
        basis.append(v)
    return basis


def bvls():
    g = [2, 0, 1, 2, 1, 1]                      # x^5 + x^4 - x^3 + x^2 - 1 over GF(3)
    G = [[0] * i + g + [0] * (5 - i) for i in range(6)]
    H = gf3_nullspace(G, 11)
    words = {tuple(sum(c[i] * G[i][j] for i in range(6)) % 3 for j in range(11))
             for c in itertools.product(range(3), repeat=6)}
    assert len(H) == 5 and len(words) == 729
    assert min(sum(1 for x in w if x) for w in words if any(w)) == 5      # the [11,6,5] Golay code
    cols = [tuple(H[r][c] for r in range(5)) for c in range(11)]
    V = list(itertools.product(range(3), repeat=5))
    idx = {v: i for i, v in enumerate(V)}
    A = np.zeros((243, 243), dtype=np.int64)
    for v in V:
        for h in cols:
            for t in (1, 2):
                A[idx[v], idx[tuple((a + t * b) % 3 for a, b in zip(v, h))]] = 1
    return A


def load(path):
    E = [tuple(map(int, line.split())) for line in open(path) if line.strip()]
    n = 1 + max(max(e) for e in E)
    A = np.zeros((n, n), dtype=np.int64)
    for a, b in E:
        A[a, b] = A[b, a] = 1
    return A


def is_srg_243(A):
    n = len(A)
    A2 = A @ A
    off = (A == 0) & ~np.eye(n, dtype=bool)
    return (n == 243 and set(A.sum(1)) == {22} and set(A2[A == 1]) == {1} and set(A2[off]) == {2}
            and not A.trace())


def analyse(A):
    n = len(A)
    N = [set(np.nonzero(A[x])[0]) for x in range(n)]
    third = lambda x, a: next(iter(N[x] & N[a]))
    ocn = lambda a, b, x: next(iter((N[a] & N[b]) - {x}))
    lines = sorted({tuple(sorted((x, a, third(x, a)))) for x in range(n) for a in N[x]})
    mate = []
    for x in range(n):
        mx = {}
        for a in N[x]:
            mx[a] = third(x, a)
        mate.append(mx)
    grids, gv, nf = set(), [0] * n, [0] * n
    for x in range(n):
        L = [l for l in lines if x in l]
        for l1, l2 in itertools.combinations(L, 2):
            a, a2 = [u for u in l1 if u != x]
            b, b2 = [u for u in l2 if u != x]
            p = {(u, w): ocn(u, w, x) for u in (a, a2) for w in (b, b2)}
            if (p[(a, b)] in N[p[(a, b2)]] and p[(a2, b)] in N[p[(a2, b2)]] and
                    p[(a, b)] in N[p[(a2, b)]] and p[(a, b2)] in N[p[(a2, b2)]]):
                gv[x] += 1
                grids.add(tuple(sorted({x, a, a2, b, b2, *p.values()})))
        for a in N[x]:
            for b in N[x] - {a, mate[x][a]}:
                y = ocn(a, b, x)
                if (N[mate[a][y]] & N[x]) - {a} != {mate[x][b]}:
                    nf[x] += 1
                    break
    return lines, sorted(grids), gv, nf


def equitable_partition(A, blocks, allowed):
    n, nb = len(A), len(blocks)
    S = [set(b) for b in blocks]
    s = Solver(name="cd15")
    top = nb
    at = [[] for _ in range(n)]
    for i, b in enumerate(blocks):
        for x in b:
            at[x].append(i + 1)
    for x in range(n):
        enc = CardEnc.equals(lits=at[x], bound=1, top_id=top, encoding=EncType.seqcounter)
        top = max(top, enc.nv)
        for c in enc.clauses:
            s.add_clause(c)
    for i, j in itertools.combinations(range(nb), 2):
        if not (S[i] & S[j]) and int(A[np.ix_(blocks[i], blocks[j])].sum()) not in allowed:
            s.add_clause([-(i + 1), -(j + 1)])
    ok = s.solve()
    part = [blocks[i] for i in range(nb) if s.get_model()[i] > 0] if ok else None
    s.delete()
    return part


def quotient(A, part):
    assert sorted(x for p in part for x in p) == list(range(len(A)))
    Q = np.zeros((len(part), len(part)), dtype=np.int64)
    for i, p in enumerate(part):
        for j, q in enumerate(part):
            counts = {int(A[x, q].sum()) for x in p}
            assert len(counts) == 1                 # equitable
            Q[i, j] = counts.pop()
    return Q


def srg_of(Q):
    n = len(Q)
    Q2 = Q @ Q
    return (n, set(map(int, Q.sum(1))), set(map(int, Q2[Q == 1])),
            set(map(int, Q2[(Q == 0) & ~np.eye(n, dtype=bool)])))


def report(name, A):
    assert is_srg_243(A), name
    lines, grids, gv, nf = analyse(A)
    out = [f"{name}: srg(243,22,1,2) verified; {len(lines)} lines; {len(grids)} grids "
           f"(per vertex {sorted(Counter(gv).items())}); non-flat flags {sum(nf)} "
           f"(per vertex {sorted(Counter(nf).items())})"]
    spread = equitable_partition(A, [list(l) for l in lines], {0, 3})
    if spread:
        Q = quotient(A, spread)
        np.fill_diagonal(Q, 0)
        out.append(f"    regular spread: yes, quotient srg{srg_of(Q)}")
    else:
        out.append("    regular spread: none (SAT solver: unsatisfiable; no proof certificate kept)")
    gp = equitable_partition(A, [list(g) for g in grids], {0, 9})
    if gp:
        Q = quotient(A, gp)
        np.fill_diagonal(Q, 0)
        where = {x: i for i, p in enumerate(gp) for x in p}
        t, inner = Counter(), 0
        for l in lines:
            cells = tuple(sorted({where[x] for x in l}))
            if len(cells) == 1:
                inner += 1
            else:
                assert len(cells) == 3
                t[cells] += 1
        tri = [c for c in itertools.combinations(range(len(gp)), 3)
               if Q[c[0], c[1]] and Q[c[0], c[2]] and Q[c[1], c[2]]]
        out.append(f"    grid partition: yes, quotient srg{srg_of(Q)}; lines inside grids {inner}; "
                   f"lines per quotient triangle (t: count) {sorted(Counter(t[c] for c in tri).items())}")
    else:
        out.append("    grid partition: none (SAT solver: unsatisfiable; no proof certificate kept)")
    return "\n".join(out)


if __name__ == "__main__":
    print(report("BvLS (built here from the ternary Golay code)", bvls()), flush=True)
    for path in sys.argv[1:]:
        print(report(path.split("/")[-1], load(path)), flush=True)
