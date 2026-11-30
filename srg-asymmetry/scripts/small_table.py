"""Certified lower bounds A(n) >= target for 12 <= n <= 19 by explicit constructions.
For each n: build candidates (random switchings of the Paley conference matrices of orders 14 and 18,
with vertices added by Lemma IV.2 / deleted), keep asymmetric ones whose minimum separation is
>= target, and run nearsym with T = 2*target - 2; certified when every listed permutation costs
>= target.  Upper bounds come from THEORY.md (U(n), Theorem V.1, uniqueness of Paley(13), Paley(17)).
"""
import sys, os, subprocess, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg, paley
from extremal_interval import cost
R = tg.ROOT
TARGET = {12: 4, 13: 5, 14: 6, 15: 6, 16: 6, 17: 7, 18: 8, 19: 8}

def seps(A):
    n = len(A); return min(int((A[i] != A[j]).sum() - 2 * A[i, j]) for i in range(n) for j in range(i + 1, n))

def adj(S):
    n = len(S); return ((np.ones((n, n), int) - np.eye(n, dtype=int) - S) // 2).astype(np.uint8)

def candidate(n, rng):
    N = 14 if n <= 16 else 18
    C = paley.conference(N - 1)
    z = rng.choice([-1, 1], N); s = -np.sign(C @ z)
    if rng.random() < 0.5: s = rng.choice([-1, 1], N)          # also plain random switchings
    Cs = (s[:, None] * C) * s[None, :]
    S = Cs.copy()
    while len(S) < n:                                          # add vertices: rows y with (S y)_i small
        m = len(S); best = None
        for _ in range(400):
            y = rng.choice([-1, 1], m)
            sc = int(np.maximum(S @ y, -10**9).max())
            if best is None or sc < best[0]: best = (sc, y)
        y = best[1]; T = np.zeros((m + 1, m + 1), int); T[:m, :m] = S; T[m, :m] = y; T[:m, m] = y; S = T
    while len(S) > n:                                          # delete random vertices
        k = rng.integers(len(S)); S = np.delete(np.delete(S, k, 0), k, 1)
    return adj(S)

def certify(A, t):
    n = len(A); txt = f"{n}\n" + "\n".join(''.join(map(str, r)) for r in A) + "\n"
    out = subprocess.run([os.path.join(R, 'scripts', 'nearsym'), str(2 * t - 2), str(n - 1), '2'], input=txt.encode(),
                         capture_output=True, env=dict(os.environ, OMP_NUM_THREADS='1')).stdout.decode()
    perms = [list(map(int, l.split('pi=')[1].split(','))) for l in out.split('\n') if 'pi=' in l]
    return min([cost(A.astype(int), p) for p in perms] + [t]) >= t

def main():
    rng = np.random.default_rng(7)
    os.makedirs(os.path.join(R, 'results', 'extremal'), exist_ok=True)
    for n in sorted(TARGET):
        t = TARGET[n]; done = False
        for trial in range(400):
            A = candidate(n, rng)
            if seps(A) < t or tg.dreadnaut_groups([A])[0][0] != 1: continue
            if certify(A, t):
                open(os.path.join(R, 'results', 'extremal', f'G_{n}.txt'), 'w').write(f"{n}\n" + "\n".join(''.join(map(str, r)) for r in A) + "\n")
                print(f'n={n}: CERTIFIED A(G) >= {t} (min separation {seps(A)}, trial {trial})', flush=True); done = True; break
        if not done: print(f'n={n}: no certificate for {t} in 400 trials', flush=True)

if __name__ == '__main__':
    main()
