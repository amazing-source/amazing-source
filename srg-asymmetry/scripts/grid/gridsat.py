# Can a Conway 99-graph contain an induced 3x3 grid?  Complete CDCL model of the 90-point completion.
# Grid points s = 0..8, s = 3*row + col. Class C_s = the 10 outside neighbours of s, points v = 10*s + i,
# mate pairs (10s+2k, 10s+2k+1) = the 5 transverse triangles at s.
# Forced structure (record round1/grid.md R1-R2): rook-adjacent classes are joined by a perfect matching,
# non-adjacent classes by a 2-regular bipartite graph meeting each mate pair at most once; inside a class only
# mate edges. Common neighbours among the 90 points (grid contributes 1 iff same class):
#   adjacent pair -> exactly 1 common neighbour, non-adjacent -> exactly 2.
# Modes: deg (degrees only), class (+ rule for same-class pairs), full (all pairs), q2 (full + every
# rook matching maps mate pairs to mate pairs).
# Symmetry breaking: classes labelled canonically along a spanning tree of rook-adjacent classes rooted at 0
# (first point of C_s hitting a new pair of C_t hits that pair's even point, pairs hit in order). Sound: any
# solution can be relabelled top-down to satisfy it, since a relabelling of a class preserves its pairs.
import sys, time, threading
from pysat.solvers import Solver
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType

MODE = sys.argv[1]
CAP = float(sys.argv[2]) if len(sys.argv) > 2 else 3600.0
pool = IDPool()
SOLVER = sys.argv[3] if len(sys.argv) > 3 else 'cadical300'
S = Solver(name=SOLVER)
nclauses = 0
def add(c):
    global nclauses
    S.add_clause(c); nclauses += 1
def new(): return pool.id(('aux', pool.top + 1))

pts = [(r, c) for r in range(3) for c in range(3)]
def rook(s, t): return s != t and (pts[s][0] == pts[t][0] or pts[s][1] == pts[t][1])
cl = lambda v: v // 10
mate = lambda v: v ^ 1
edge = {}
for u in range(90):
    for w in range(u + 1, 90):
        edge[(u, w)] = (w == mate(u)) if cl(u) == cl(w) else pool.id(('e', u, w))
def E(u, w): return edge[(u, w) if u < w else (w, u)]

# degrees
for s in range(9):
    for t in range(9):
        if s == t: continue
        k = 1 if rook(s, t) else 2
        for i in range(10):
            lits = [E(10*s + i, 10*t + j) for j in range(10)]
            for c in CardEnc.equals(lits=lits, bound=k, vpool=pool, encoding=EncType.seqcounter).clauses: add(c)
        if not rook(s, t):
            for i in range(10):
                for k2 in range(5):
                    add([-E(10*s + i, 10*t + 2*k2), -E(10*s + i, 10*t + 2*k2 + 1)])

# symmetry breaking along the tree 0->1,0->2,0->3,0->6,3->4,3->5,6->7,6->8
for (s, t) in [(0, 1), (0, 2), (0, 3), (0, 6), (3, 4), (3, 5), (6, 7), (6, 8)]:
    h = [[False]*5]
    for x in range(10):
        u = 10*s + x
        nxt = []
        for k in range(5):
            ev, od = E(u, 10*t + 2*k), E(u, 10*t + 2*k + 1)
            hk = h[x][k]
            if hk is False: add([-od])
            else: add([-od, hk])
            prev = True if k == 0 else h[x][k-1]
            if hk is False and prev is False: add([-ev])
            elif hk is False: add([-ev, prev])
            elif prev is False: add([-ev, hk])
            elif prev is not True: add([-ev, hk, prev])
            nv = new()        # h[x+1][k] <-> hk or ev or od
            add([-nv, ev, od] + ([hk] if hk is not False else []))
            add([nv, -ev]); add([nv, -od])
            if hk is not False: add([nv, -hk])
            nxt.append(nv)
        for k in range(1, 5): add([-nxt[k], nxt[k-1]])
        h.append(nxt)

def AND(a, b):
    if a is False or b is False: return False
    if a is True: return b
    if b is True: return a
    p = new(); add([-p, a]); add([-p, b]); add([p, -a, -b]); return p
def OR(a, b):
    if a is True or b is True: return True
    if a is False: return b
    if b is False: return a
    p = new(); add([p, -a]); add([p, -b]); add([-p, a, b]); return p
def counter(lits, K=3):
    prev = [True] + [False]*K
    for x in lits:
        cur = [True] + [OR(prev[j], AND(prev[j-1], x)) for j in range(1, K + 1)]
        prev = cur
    return prev                     # prev[j] <-> (sum >= j), exactly

def require(cond, outs, n):         # cond -> (sum == n); cond is a literal or True
    pre = [] if cond is True else [-cond]
    def need(lit, val):
        if lit is True or lit is False:
            if (lit is True) != val: add(pre) if pre else add([])
            return
        add(pre + ([lit] if val else [-lit]))
    if n < 0: add(pre) if pre else add([]); return
    if n >= 1: need(outs[n], True)
    if n + 1 <= 3: need(outs[n + 1], False)

if MODE in ('class', 'full', 'q2', 'line2', 'line2b', 'anchor'):
    for u in range(90):
        for w in range(u + 1, 90):
            same = cl(u) == cl(w)
            if MODE == 'class' and not same: continue
            prods = []
            for z in range(90):
                if z == u or z == w: continue
                p = AND(E(u, z), E(w, z))
                if p is not False: prods.append(p)
            const = sum(1 for p in prods if p is True); lits = [p for p in prods if p is not True]
            outs = counter(lits)
            g = 1 if same else 0
            euw = E(u, w)
            if euw is True: require(True, outs, 1 - g - const)
            elif euw is False: require(True, outs, 2 - g - const)
            else:
                require(euw, outs, 1 - g - const); require(-euw, outs, 2 - g - const)
if MODE in ('line2', 'line2b'):   # a second grid on row 0: pair 0 of class 0 carried around row 0 unflipped (Lemma A)
    for (u, w) in [(0, 10), (1, 11), (0, 20), (1, 21), (10, 20), (11, 21)]: add([E(u, w)])

if MODE == 'line2b':
    # Helper constraints for two grids S, S' sharing row 0 (all implied by the model; proved by hand):
    # S' \ row 0 = points {0,1,10,11,20,21} (a_j = 10j, a'_j = 10j+1); Z_j = points 2..9 of class j.
    SP = [0, 1, 10, 11, 20, 21]; colb = lambda b: b // 10
    for x in range(30, 90):                                    # far points: classes 3..8
        lits = [E(x, b) for b in SP]
        for c in CardEnc.equals(lits=lits, bound=1, vpool=pool, encoding=EncType.seqcounter).clauses: add(c)
    for g in range(3, 9):                                      # cell sizes 1 (same column) / 2
        for b in SP:
            lits = [E(10*g + i, b) for i in range(10)]
            k = 1 if g % 3 == colb(b) else 2
            for c in CardEnc.equals(lits=lits, bound=k, vpool=pool, encoding=EncType.seqcounter).clauses: add(c)
    for x in range(30, 90):                                    # Z-neighbour counts, given sigma'(x)
        cx = (x // 10) % 3
        for j in range(3):
            outs = counter([E(x, 10*j + i) for i in range(2, 10)])
            for b in SP:
                require(E(x, b), outs, 2 - (cx == j) - (colb(b) == j))
    for j in range(3):                                         # Z points never touch S' off their own p_j
        for z in range(10*j + 2, 10*j + 10):
            for b in SP:
                if colb(b) != j: add([-E(z, b)])
if MODE == 'q2':
    for s in range(9):
        for t in range(9):
            if rook(s, t):
                for i in range(10):
                    for j in range(10):
                        add([-E(10*s + i, 10*t + j), E(10*s + (i ^ 1), 10*t + (j ^ 1))])


if MODE == 'anchor':
    # argv[4] = four 40-bit edge masks (2-factors of CP(5) on C_0) for the far classes 4, 5, 7, 8 (comma-separated)
    EL = [(a, b) for a in range(10) for b in range(a + 1, 10) if b != (a ^ 1)]
    masks = [int(x) for x in sys.argv[4].split(',')]
    for t, m in zip([4, 5, 7, 8], masks):
        Ft = set(EL[e] for e in range(40) if m >> e & 1)
        assert len(Ft) == 10
        for (a, b) in EL:
            if (a, b) in Ft: continue
            for i in range(10):
                add([-E(a, 10*t + i), -E(b, 10*t + i)])
    BUDGET = 200000
else:
    BUDGET = 2000000
print(f"mode {MODE}: vars {pool.top}, clauses {nclauses}", flush=True)
t0 = time.time(); res = None
if SOLVER.startswith('kissat'):
    res = S.solve()                                  # no budgets/stats in PySAT's Kissat: killed externally at the cap
else:
    while time.time() - t0 < CAP:
        S.conf_budget(BUDGET); res = S.solve_limited()
        if res is not None: break
        print(f"mode {MODE} [{SOLVER}]: {time.time()-t0:.0f} s, stats {S.accum_stats()}", flush=True)
st = S.accum_stats() if not SOLVER.startswith('kissat') else {}
print(f"mode {MODE}: result {res} after {time.time()-t0:.1f} s; stats {st}", flush=True)
if res:
    m = set(l for l in S.get_model() if l > 0)
    adj = [[0]*99 for _ in range(99)]
    for a in range(9):
        for b in range(9):
            if rook(a, b): adj[a][b] = 1
    for u in range(90):
        adj[9 + u][cl(u)] = adj[cl(u)][9 + u] = 1
        for w in range(u + 1, 90):
            e = E(u, w)
            if e is True or (e is not False and e in m): adj[9 + u][9 + w] = adj[9 + w][9 + u] = 1
    # checks: degrees, and (for full/q2) the srg conditions on the whole 99-vertex graph
    deg = [sum(r) for r in adj]
    bad = 0
    if MODE in ('full', 'q2', 'line2', 'line2b', 'anchor'):
        for a in range(99):
            for b in range(a + 1, 99):
                cn = sum(adj[a][z] & adj[b][z] for z in range(99))
                if cn != (1 if adj[a][b] else 2): bad += 1
        print(f"VERIFY 99-vertex graph: degrees {set(deg)}, pairs violating lambda/mu: {bad}", flush=True)
        if bad == 0 and set(deg) == {14}:
            open('CONWAY_CANDIDATE.txt', 'w').write('\n'.join(''.join(map(str, r)) for r in adj))
            print("!!! A srg(99,14,1,2) was found and written to CONWAY_CANDIDATE.txt", flush=True)
    else:
        ok = all(deg[9 + u] == 14 for u in range(90))
        if MODE == 'class':
            viol = 0
            for u in range(90):
                for w in range(u + 1, 90):
                    if cl(u) != cl(w): continue
                    cn = sum(adj[9+u][z] & adj[9+w][z] for z in range(99))
                    viol += cn != (1 if adj[9+u][9+w] else 2)
            print(f"sanity {MODE}: outside degrees 14: {ok}; same-class rule violations: {viol}", flush=True)
        else:
            print(f"sanity {MODE}: outside degrees 14: {ok}", flush=True)
