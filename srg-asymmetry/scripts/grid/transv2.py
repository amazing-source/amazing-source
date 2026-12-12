# Transversal test, take 2: reach locally valid configurations by local search, then measure the top
# eigenvalue of H|X on zero-class-sum functions (must be <= 3 in a real grid) and the bottom (>= -4).
import numpy as np, random, sys
rng = random.Random(int(sys.argv[1])); NS = int(sys.argv[2])
Q = np.zeros((30, 27)); col = 0
for c in range(3):
    U, s, Vt = np.linalg.svd(np.eye(10) - np.ones((10, 10))/10); Q[10*c:10*c+10, col:col+9] = U[:, :9]; col += 9
PAIRS = [(0, 1), (1, 2), (0, 2)]
def adj_of(perms):
    A = np.zeros((30, 30), dtype=int)
    for c in range(3):
        for k in range(5): A[10*c+2*k, 10*c+2*k+1] = A[10*c+2*k+1, 10*c+2*k] = 1
    for (c1, c2), (p1, p2) in zip(PAIRS, perms):
        for i in range(10):
            for j in (p1[i], p2[i]):
                A[10*c1+i, 10*c2+j] += 1; A[10*c2+j, 10*c1+i] += 1
    return A
def viol(A):
    v = int((A > 1).sum())                                     # double edges (p1[i] == p2[i])
    C2 = A @ A
    same = np.equal.outer(np.arange(30)//10, np.arange(30)//10)
    iu = np.triu_indices(30, 1)
    a = A[iu] > 0; s = same[iu]; c = C2[iu]
    lim = np.where(s & a, 0, np.where(s, 1, np.where(a, 1, 2)))
    v += int(np.maximum(c - lim, 0).sum())
    # pair rule: a point adjacent to both points of a mate pair in another class
    for x in range(30):
        for cc in range(3):
            if cc == x//10: continue
            for k in range(5):
                if A[x, 10*cc+2*k] and A[x, 10*cc+2*k+1]: v += 1
    return v
tops, bots = [], []
for samp in range(NS):
    perms = []
    for _ in PAIRS:
        p1 = list(range(10)); rng.shuffle(p1); p2 = list(range(10)); rng.shuffle(p2); perms.append([p1, p2])
    A = adj_of(perms); cur = viol(A); steps = 0
    while cur > 0 and steps < 20000:
        b = rng.randrange(3); w = rng.randrange(2); i, j = rng.sample(range(10), 2)
        p = perms[b][w]; p[i], p[j] = p[j], p[i]
        A2 = adj_of(perms); n = viol(A2)
        if n <= cur: cur = n
        else: p[i], p[j] = p[j], p[i]
        steps += 1
    if cur > 0: continue
    ev = np.linalg.eigvalsh(Q.T @ adj_of(perms).astype(float) @ Q)
    tops.append(ev[-1]); bots.append(ev[0])
tops = np.array(tops); bots = np.array(bots)
print(f"locally valid samples {len(tops)} of {NS}; top eigenvalue on W: min {tops.min():.4f} median {np.median(tops):.4f} max {tops.max():.4f}; "
      f"bottom: min {bots.min():.4f} median {np.median(bots):.4f}; pass (top<=3 & bottom>=-4): {int(((tops<=3+1e-9)&(bots>=-4-1e-9)).sum())}")
