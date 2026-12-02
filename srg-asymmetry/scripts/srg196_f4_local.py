"""SRG196_OBJECT.md §5. F4 codes of length 13 as candidates for the local incidence of a diamond-free srg(196,39,2,9) at a vertex x:
u in Delta(x) <-> vector t_u in F4^13 (support = 9 lines met, entry = which point of the triangle).
Needed: 156 weight-9 vectors, each (line, point) used 36 times, each pair of (line,point) on different lines 8 times,
and rank_2 of [1 + D_uw] <= 9 where D_uw = #{lines met by both at different points}."""
import itertools, numpy as np
from collections import Counter
# F4 = {0,1,w,w^2} as ints 0,1,2,3 ; addition = xor ; multiplication table
MUL = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
INV = [None,1,3,2]
def padd(a, b):
    n = max(len(a), len(b)); return [ (a[i] if i < len(a) else 0) ^ (b[i] if i < len(b) else 0) for i in range(n)]
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] ^= MUL[x][y]
    return r
def pmod(a, m):
    a = a[:]
    while len(a) >= len(m) and any(a):
        while a and a[-1] == 0: a.pop()
        if len(a) < len(m): break
        c = MUL[a[-1]][INV[m[-1]]]; sh = len(a) - len(m)
        for i, y in enumerate(m): a[sh + i] ^= MUL[c][y]
        while a and a[-1] == 0: a.pop()
    return a
xn1 = [1] + [0] * 12 + [1]   # x^13 + 1 (char 2)
divs = []
for coeffs in itertools.product(range(4), repeat=6):
    g = list(coeffs) + [1]           # monic degree 6
    if g[0] == 0: continue
    if not pmod(xn1, g): divs.append(g)
print('monic degree-6 divisors of x^13-1 over F4:', len(divs))
def code_from_gen(g, n=13):
    k = n - (len(g) - 1)
    rows = []
    for i in range(k): rows.append([0] * i + g + [0] * (n - len(g) - i))
    words = set()
    for coef in itertools.product(range(4), repeat=k):
        w = [0] * n
        for c, r in zip(coef, rows):
            if c:
                for j in range(n): w[j] ^= MUL[c][r[j]]
        words.add(tuple(w))
    return words
def analyse(words, label):
    wd = Counter(sum(1 for x in w if x) for w in words)
    print(label, 'weight distribution', sorted(wd.items()))
    W9 = [w for w in words if sum(1 for x in w if x) == 9]
    if not W9: return
    # GDD check: (line,point) counts and pair counts
    pc = Counter(); pp = Counter()
    for w in W9:
        sup = [(l, w[l]) for l in range(13) if w[l]]
        for s in sup: pc[s] += 1
        for s, t in itertools.combinations(sup, 2): pp[(s, t)] += 1
    print('  #weight-9:', len(W9), ' (line,point) counts:', sorted(Counter(pc.values()).items()),
          ' pair counts:', sorted(Counter(pp.values()).items()), ' pairs never covered:', 702 - len(pp))
    T = np.array(W9)
    D = np.zeros((len(W9), len(W9)), int)
    for i in range(len(W9)):
        a = T[i]
        D[i] = ((a != 0) & (T != 0) & (a != T)).sum(1)
    G = (1 + D) % 2
    # rank over F2
    M = G.copy() % 2; r = 0; rows, cols = M.shape
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i, c]), None)
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]
        for i in range(rows):
            if i != r and M[i, c]: M[i] ^= M[r]
        r += 1
    print('  rank_2 [1 + D_uw] =', r, '(needed <= 9)')
for g in divs:
    words = code_from_gen(g)
    analyse(words, f'cyclic [13,7] code g={g}')
    # even-like subcode: multiply generator by (x+1)
    analyse(code_from_gen(pmul(g, [1, 1])), f'  its [13,6] subcode')
