"""|Aut(Gamma_f)| for all Polujan-Pott homogeneous cubic bent functions (n = 6, 8, 10, 12), plus a 4VC spot check.
usage: pp_groups.py json [names...]"""
import sys, json, subprocess, time, random, numpy as np

def walsh(f):
    w = (1 - 2 * f).astype(np.int64).copy(); h = 1
    while h < len(w):
        w = w.reshape(-1, 2 * h); a, b = w[:, :h].copy(), w[:, h:].copy(); w[:, :h], w[:, h:] = a + b, a - b
        w = w.reshape(-1); h *= 2
    return w

def aut(A):
    n = len(A)
    txt = f"n={n} g\n" + ";\n".join(' '.join(map(str, np.nonzero(A[i, i + 1:])[0] + i + 1)) for i in range(n)) + ".\nx\n"
    out = subprocess.run(['dreadnaut'], input=('-m\n' + txt).encode(), capture_output=True).stdout.decode()
    for line in out.split('\n'):
        if 'grpsize=' in line: return line.split('grpsize=')[1].split(';')[0].strip(), line.split('orbit')[0].strip().split()[-1]

d = json.load(open(sys.argv[1])); names = sys.argv[2:] or list(d)
rng = random.Random(0)
for name in names:
    e = d[name]; n = e['n']; N = 1 << n; x = np.arange(N); f = np.zeros(N, dtype=np.int64)
    for m in e['monomials_1based_x1_to_xn']:
        t = np.ones(N, dtype=np.int64)
        for i in m: t &= (x >> (i - 1)) & 1
        f ^= t
    bent = set(np.abs(walsh(f)).tolist()) == {1 << (n // 2)}
    A = (f[np.bitwise_xor.outer(x, x)] ^ f[:, None] ^ f[None, :]).astype(np.int8)[1:, 1:]
    np.fill_diagonal(A, 0)
    # 4VC spot check at 3 vertices
    Af = A.astype(np.float32); ea, en = set(), set()
    for v in rng.sample(range(N - 1), 3):
        nb = np.nonzero(A[v])[0]; C = Af[:, nb]; M = C @ Af[np.ix_(nb, nb)]
        eps = np.rint((M * C).sum(1) / 2).astype(np.int64)
        ea |= set(eps[A[v] == 1].tolist()); en |= set(eps[(A[v] == 0) & (np.arange(N - 1) != v)].tolist())
    t0 = time.time(); g, orb = aut(A)
    print(f'{name}: n={n}, bent {bent}, eps edges {sorted(ea)}, non-edges {sorted(en)}, |Aut| = {g}, orbits {orb} ({time.time()-t0:.0f}s)', flush=True)
