"""FOUR_VERTEX.md Proposition 9.10 check. Bent descendants Gamma_f on F_2^8: is S(x,y) (Theorem B) two-valued by adjacency only when deg f <= 3?
f(x,y) = x.pi(y) + g(y) (Maiorana-McFarland), x,y in F_2^4.  Also the 2-rank of Gamma_f."""
import itertools, random, numpy as np
n, m, N = 8, 4, 256
def fwht(a):
    a = a.copy(); h = 1
    while h < a.shape[-1]:
        a = a.reshape(a.shape[:-1] + (-1, 2 * h)); lo, hi = a[..., :h].copy(), a[..., h:].copy()
        a[..., :h], a[..., h:] = lo + hi, lo - hi; a = a.reshape(a.shape[:-2] + (-1,)); h *= 2
    return a
def anf_degree(t):
    a = t.copy()
    for i in range(n):
        for z in range(N):
            if z >> i & 1: a[z] ^= a[z ^ (1 << i)]
    return max(bin(z).count('1') for z in range(N) if a[z])
def rank2(rows):
    basis = []
    for r in rows:
        for b in basis: r = min(r, r ^ b)
        if r: basis.append(r)
    return len(basis)
rng = random.Random(1); z = np.arange(N)
def test(f):
    F = 1 - 2 * f; Fh = fwht(F[None, :])[0]; assert set(np.abs(Fh)) == {16}
    dual = (Fh < 0).astype(np.int64)
    if f[0]: f = f ^ 1
    pairs = [(x, y) for x in range(1, N) for y in range(x + 1, N)]
    X = np.array([p[0] for p in pairs]); Y = np.array([p[1] for p in pairs])
    DD = f[z] ^ f[z[None, :] ^ X[:, None]] ^ f[z[None, :] ^ Y[:, None]] ^ f[z[None, :] ^ (X ^ Y)[:, None]]
    K = (1 - 2 * (f[None, :] ^ DD)).astype(np.int64)
    Kh = fwht(K)
    S = (Kh ** 2 * (1 - 2 * dual)[None, :]).sum(axis=1) // 16
    adj = f[X ^ Y] ^ f[X] ^ f[Y]
    vals = {a: sorted(set(S[adj == a].tolist())) for a in (0, 1)}
    rows = [int(''.join(str(int(f[a ^ b] ^ f[a] ^ f[b])) for b in range(1, N)), 2) for a in range(1, N)]
    return vals, rank2(rows)

def random_permutations():
    perms_deg = {}    
    for trial in range(400):
        pi = list(range(16)); rng.shuffle(pi); pi = np.array(pi)
        g = np.array([rng.randrange(2) for _ in range(16)])
        if trial % 2: g = np.zeros(16, dtype=np.int64)
        f = np.array([bin((u & pi[v])).count('1') & 1 for w in range(N) for u, v in [(w & 15, w >> 4)]]) ^ g[z >> 4]
        d = anf_degree(f.astype(np.int64))
        if perms_deg.get(d, 0) >= 4: continue
        perms_deg[d] = perms_deg.get(d, 0) + 1
        vals, r = test(f.astype(np.int64))
        fourvc = all(len(v) == 1 for v in vals.values())
        print(f'deg {d}: 4VC {fourvc}; distinct S on non-edges {len(vals[0])}, on edges {len(vals[1])}; 2-rank {r}')
        if all(c >= 4 for c in perms_deg.values()) and len(perms_deg) >= 3: break

def controls():
    # GF(16) cube map (algebraic degree 2), conjugated by random linear maps; g of chosen degree
    def gf16_mul(a, b):
        r = 0
        for i in range(4):
            if b >> i & 1: r ^= a << i
        for i in (7, 6, 5, 4):
            if r >> i & 1: r ^= 0b10011 << (i - 4)
        return r
    cube = [gf16_mul(gf16_mul(y, y), y) for y in range(16)]
    def rand_gl():
        while True:
            M = [rng.randrange(1, 16) for _ in range(4)]
            if rank2(M) == 4: return M
    def apply(M, y): return np.bitwise_xor.reduce([M[i] for i in range(4) if y >> i & 1] or [0])
    def mono_poly(degmax):
        terms = [t for t in range(16) if bin(t).count('1') <= degmax and t]
        chosen = [t for t in terms if rng.random() < 0.5]
        return np.array([sum(((y & t) == t) for t in chosen) & 1 for y in range(16)])
    for label, degg in (('cubic: pi linear, deg g=3', 3), ('quartic: pi linear, deg g=4', 4)):
        for _ in range(3):
            L1, L2 = rand_gl(), rand_gl()
            pi = np.array([apply(L2, apply(L1, y)) for y in range(16)])
            top = 7 if degg == 3 else 15          # force the monomial of degree degg
            g = mono_poly(degg - 1) ^ np.array([1 if (y & top) == top else 0 for y in range(16)])
            f = np.array([bin((w & 15) & pi[w >> 4]).count('1') & 1 for w in range(N)]) ^ g[z >> 4]
            d = anf_degree(f.astype(np.int64)); vals, r = test(f.astype(np.int64))
            print(f'{label}: deg {d}; 4VC {all(len(v) == 1 for v in vals.values())}; S values {vals}; 2-rank {r}' if d <= 3 else
                  f'{label}: deg {d}; 4VC {all(len(v) == 1 for v in vals.values())}; distinct S {len(vals[0])}/{len(vals[1])}; 2-rank {r}')

if __name__ == '__main__':
    print('Random permutations pi (f of degree 4):')
    random_permutations()
    print('Linear pi:')
    controls()
