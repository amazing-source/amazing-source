"""Constructions for the exact-maximum table beyond conference orders.
  confplus N m t seed : switched Paley conference matrix of order N (= q+1) plus m new vertices whose
                        Seidel rows y satisfy C'y <= N-1-2t entrywise and are pairwise >= t apart
                        (so every separation is >= t when (N-2)/2 >= t).
  delete fam k seed   : an asymmetric graph of the g6 family with k random vertices deleted.
  double fam idx      : the doubling [[S, S+I],[S+I, -S]] of a conference graph from a g6 family.
  file path           : adjacency matrix from a file (n rows of 0/1, optional FOUND header).
Writes work/ext_<n>_<tag>.txt (n, then rows) and prints min separation and |Aut|.
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg, paley

def seps(A):
    n = len(A); A = A.astype(int)
    return min(int((A[i] != A[j]).sum() - 2 * A[i, j]) for i in range(n) for j in range(i + 1, n))

def to_adj(S):
    n = len(S); return ((np.ones((n, n), int) - np.eye(n, dtype=int) - S) // 2).astype(np.uint8)

def to_seidel(A):
    n = len(A); return np.ones((n, n), int) - np.eye(n, dtype=int) - 2 * A.astype(int)

def find_vec(C, bound, rng, avoid, dmin, tries=200000):
    """local search for y in {+-1}^N with (C y)_i <= bound for all i and Hamming distance >= dmin to avoid."""
    N = len(C)
    for _ in range(50):
        y = rng.choice([-1, 1], N)
        for it in range(tries):
            v = C @ y; bad = np.maximum(v - bound, 0).sum()
            dist_bad = sum(max(0, dmin - int((y != a).sum())) for a in avoid)
            if bad == 0 and dist_bad == 0: return y
            # flip the coordinate that most reduces the violation
            best, bk = None, None
            for k in rng.permutation(N)[:N]:
                y[k] = -y[k]
                v2 = C @ y; b2 = np.maximum(v2 - bound, 0).sum() + 3 * sum(max(0, dmin - int((y != a).sum())) for a in avoid)
                y[k] = -y[k]
                if best is None or b2 < best or (b2 == best and rng.random() < 0.3): best, bk = b2, k
            y[bk] = -y[bk]
    return None

def confplus(N, m, t, seed):
    rng = np.random.default_rng(seed); q = N - 1
    C = paley.conference(q)
    z = rng.choice([-1, 1], N); s = -np.sign(C @ z)            # Lemma IV.2 switching
    Cs = (s[:, None] * C) * s[None, :]
    ys = [s * z]                                               # (Cs y)_i = -|(Cz)_i| <= -1
    while len(ys) < m:
        y = find_vec(Cs, N - 1 - 2 * t, rng, ys, t)
        if y is None: raise SystemExit('no vector found')
        ys.append(y)
    n = N + m; S = np.zeros((n, n), int); S[:N, :N] = Cs
    for a, y in enumerate(ys):
        S[N + a, :N] = y; S[:N, N + a] = y
    for a in range(m):
        for b in range(a + 1, m):
            S[N + a, N + b] = S[N + b, N + a] = rng.choice([-1, 1])
    return to_adj(S), f'conf{N}+{m}'

def main():
    mode = sys.argv[1]
    if mode == 'confplus':
        N, m, t, seed = map(int, sys.argv[2:6]); A, tag = confplus(N, m, t, seed)
    elif mode == 'delete':
        fam, k, seed = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
        F = tg.read_g6(os.path.join(tg.G6, fam + '.g6')); rng = np.random.default_rng(seed)
        grp = tg.dreadnaut_groups(F[:60]); base = F[[i for i, g in enumerate(grp) if g[0] == 1][seed % len([1 for g in grp if g[0] == 1])]]
        dele = sorted(rng.choice(len(base), k, replace=False).tolist())
        A = np.delete(np.delete(base, dele, 0), dele, 1); tag = f'{fam}-minus{k}'
    elif mode == 'double':
        fam, idx = sys.argv[2], int(sys.argv[3])
        P = tg.read_g6(os.path.join(tg.G6, fam + '.g6'))[idx].astype(int); q = len(P)
        SP = to_seidel(P); I = np.eye(q, dtype=int)
        A = to_adj(np.block([[SP, SP + I], [SP + I, -SP]])); tag = f'double-{fam}-{idx}'
    elif mode == 'file':
        L = [l.strip() for l in open(sys.argv[2]) if l.strip() and set(l.strip()) <= {'0', '1'}]
        A = np.array([[int(c) for c in r] for r in L], dtype=np.uint8); tag = os.path.basename(sys.argv[2]).split('.')[0]
    n = len(A); t = seps(A); aut = tg.dreadnaut_groups([A.astype(np.uint8)])[0]
    out = os.path.join(tg.ROOT, 'work', f'ext_{n}_{tag}.txt')
    open(out, 'w').write(f"{n}\n" + "\n".join(''.join(map(str, r)) for r in A) + "\n")
    print(f'n={n} {tag}: min separation {t}, |Aut| = {aut[0]}, degrees {sorted(set(A.sum(1).tolist()))} -> {out}')

if __name__ == '__main__':
    main()
