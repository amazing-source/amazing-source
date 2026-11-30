"""Simulated annealing for cubic bent functions on F_2^n (no symmetry imposed).
State: coefficients of the 165 quadratic and cubic monomials (n=10).  Cost: sum_v (W(v)^2 - 2^n)^2 / 2^n.
Every bent function found is saved (truth table) with its number of fast points (a != 0 with D_a f affine).
usage: anneal_cubic_bent.py seed runs steps"""
import sys, itertools, random, time, numpy as np
n = 10; N = 1 << n; x = np.arange(N)
mons = [m for d in (2, 3) for m in itertools.combinations(range(n), d)]
tabs = []
for m in mons:
    t = np.ones(N, dtype=np.int64)
    for i in m: t &= (x >> i) & 1
    tabs.append(t)
tabs = np.array(tabs)
def walsh(f):
    w = (1 - 2 * f).astype(np.int64); h = 1
    while h < N:
        w = w.reshape(-1, 2 * h); a = w[:, :h].copy(); b = w[:, h:]
        w = np.concatenate([a + b, a - b], axis=1).reshape(-1); h *= 2
    return w
def cost(f):
    w = walsh(f); return float(((w * w - N) ** 2).sum()) / N
def fast_points(f):
    cnt = 0
    for a in range(1, N):
        d = f ^ f[x ^ a]
        # affine iff all second derivatives vanish: check d(x)+d(x^e_i) constant in x for each i
        if all(len(set((d ^ d[x ^ (1 << i)]).tolist())) == 1 for i in range(n)): cnt += 1
    return cnt
def main():
    seed, runs, steps = map(int, sys.argv[1:4]); rng = random.Random(seed)
    found = 0
    for r in range(runs):
        c = np.array([rng.random() < 0.5 for _ in mons]); f = (c @ tabs) % 2
        cur = cost(f); T = 4000.0
        for s in range(steps):
            i = rng.randrange(len(mons)); g = f ^ tabs[i]; cg = cost(g)
            if cg <= cur or rng.random() < np.exp(-(cg - cur) / T):
                f, cur = g, cg; c[i] ^= 1
            T *= 0.9995
            if cur == 0:
                fp = fast_points(f); found += 1
                pass
                print(f'run {r}: BENT cubic found at step {s}, fast points: {fp}', flush=True)
                break
        else:
            print(f'run {r}: no bent function (final cost {cur:.0f})', flush=True)
main()
