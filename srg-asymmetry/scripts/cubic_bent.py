"""Random cubic Maiorana-McFarland bent functions f(x,y) = <x, pi(y)> + g(y) on F_2^10 (x,y in F_2^5),
pi = L1 o (y -> y^3 in F_32) o L2 (a quadratic permutation), g a random cubic with g(0)=0.
Graph: vertices F_2^10 \\ {0}, x ~ y iff f(x^y)^f(x)^f(y) = 1  -> srg(1023,512,256,256).
Prints bentness, SRG check, a 4VC spot check and |Aut| (dreadnaut).
usage: cubic_bent.py seed [count]"""
import sys, random, itertools, subprocess, numpy as np

def gf32_mul(a, b):
    r = 0
    for i in range(5):
        if b >> i & 1: r ^= a << i
    for i in range(9, 4, -1):
        if r >> i & 1: r ^= 0b100101 << (i - 5)     # x^5 + x^2 + 1
    return r

def rand_inv(rng):
    while True:
        M = [rng.randrange(1, 32) for _ in range(5)]
        # columns M[i] = image of e_i; invertible iff images independent
        span = {0}
        ok = True
        for c in M:
            if c in span: ok = False; break
            span |= {s ^ c for s in span}
        if ok: return M

def apply(M, v):
    r = 0
    for i in range(5):
        if v >> i & 1: r ^= M[i]
    return r

def make_f(rng):
    L1, L2 = rand_inv(rng), rand_inv(rng)
    cube = [gf32_mul(gf32_mul(y, y), y) for y in range(32)]
    pi = [apply(L1, cube[apply(L2, y)]) for y in range(32)]
    assert sorted(pi) == list(range(32))
    mons = [m for d in (1, 2, 3) for m in itertools.combinations(range(5), d)]
    coef = [m for m in mons if rng.random() < 0.5]
    g = [sum(all(y >> i & 1 for i in m) for m in coef) % 2 for y in range(32)]
    f = np.array([(bin((v & 31) & pi[v >> 5]).count('1') + g[v >> 5]) % 2 for v in range(1024)], dtype=np.int64)
    return f

def walsh(f):
    w = (1 - 2 * f).astype(np.int64).copy(); h = 1
    while h < len(w):
        w = w.reshape(-1, 2 * h); a, b = w[:, :h].copy(), w[:, h:].copy(); w[:, :h], w[:, h:] = a + b, a - b
        w = w.reshape(-1); h *= 2
    return set(w.tolist())

def aut_order(A):
    n = len(A)
    txt = f"n={n} g\n" + ";\n".join(' '.join(map(str, np.nonzero(A[i, i + 1:])[0] + i + 1)) for i in range(n)) + ".\nx\n"
    out = subprocess.run(['dreadnaut'], input=('-m\n' + txt).encode(), capture_output=True).stdout.decode()
    for line in out.split('\n'):
        if 'grpsize=' in line: return line.split('grpsize=')[1].split(';')[0].strip(), line.split('orbit')[0].strip().split()[-1]

def main():
    seed = int(sys.argv[1]); cnt = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = random.Random(seed)
    for t in range(cnt):
        f = make_f(rng)
        assert f[0] == 0
        ws = walsh(f)
        idx = np.arange(1024)
        A = (f[np.bitwise_xor.outer(idx, idx)] ^ f[:, None] ^ f[None, :]).astype(np.int64)[1:, 1:]
        np.fill_diagonal(A, 0)
        k = set(A.sum(1).tolist())
        # strong regularity
        A2 = A @ A; off = ~np.eye(1023, dtype=bool)
        lam = set(A2[(A == 1)].tolist()); mu = set(A2[(A == 0) & off].tolist())
        # 4VC spot check at 6 random vertices (full rows)
        e_adj, e_non = set(), set()
        Af = A.astype(np.float32)
        for x in rng.sample(range(1023), 6):
            nb = np.nonzero(A[x])[0]; C = Af[:, nb]; M = C @ Af[np.ix_(nb, nb)]
            e = np.rint((M * C).sum(1) / 2).astype(np.int64)
            e_adj |= set(e[A[x] == 1].tolist()); e_non |= set(e[(A[x] == 0) & (np.arange(1023) != x)].tolist())
        grp, orb = aut_order(A)
        print(f'seed {seed} #{t}: Walsh {sorted(ws)}, k {k}, lambda {lam}, mu {mu}, eps on edges {sorted(e_adj)}, '
              f'on non-edges {sorted(e_non)}, |Aut| = {grp}, orbits {orb}', flush=True)
        pass

if __name__ == '__main__':
    main()
