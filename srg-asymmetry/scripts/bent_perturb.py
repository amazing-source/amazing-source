"""Start from the cubic bent function h_4^10 (Polujan-Pott, as encoded in verify_4vc_order9.py) and add random
quadratic forms q.  Whenever h + q is bent (still cubic), the graph Gamma_{h+q} is a 4VC srg(1023,512,256,256)
(degree <= 3).  Report |Aut| (dreadnaut) and save the functions.
usage: bent_perturb.py seed tries"""
import sys, random, itertools, subprocess, numpy as np
CODE = '3nbrkdcktp5euatcfbbrevhk'
N = 1024

def h4():
    flags = ''.join(f'{int(c,32):05b}' for c in CODE)
    terms = [sum(1 << i for i in t) for t, b in zip(itertools.combinations(range(10), 3), flags) if b == '1']
    return np.array([sum((x & t) == t for t in terms) % 2 for x in range(N)], dtype=np.int64)

def walsh(f):
    w = (1 - 2 * f).astype(np.int64).copy(); h = 1
    while h < len(w):
        w = w.reshape(-1, 2 * h); a, b = w[:, :h].copy(), w[:, h:].copy(); w[:, :h], w[:, h:] = a + b, a - b
        w = w.reshape(-1); h *= 2
    return w

def graph(f):
    idx = np.arange(N)
    A = (f[np.bitwise_xor.outer(idx, idx)] ^ f[:, None] ^ f[None, :]).astype(np.int64)[1:, 1:]
    np.fill_diagonal(A, 0); return A

def aut(A):
    n = len(A)
    txt = f"n={n} g\n" + ";\n".join(' '.join(map(str, np.nonzero(A[i, i + 1:])[0] + i + 1)) for i in range(n)) + ".\nx\n"
    out = subprocess.run(['dreadnaut'], input=('-m\n' + txt).encode(), capture_output=True).stdout.decode()
    for line in out.split('\n'):
        if 'grpsize=' in line: return line.split('grpsize=')[1].split(';')[0].strip()

def main():
    seed, tries = int(sys.argv[1]), int(sys.argv[2]); rng = random.Random(seed)
    h = h4(); assert set(np.abs(walsh(h)).tolist()) == {32}
    print('h_4^10 graph |Aut| =', aut(graph(h)), flush=True)
    pairs = list(itertools.combinations(range(10), 2)); x = np.arange(N)
    bits = [(x >> i) & 1 for i in range(10)]
    found = 0
    for t in range(tries):
        Q = [p for p in pairs if rng.random() < 0.5]
        q = np.zeros(N, dtype=np.int64)
        for i, j in Q: q ^= bits[i] & bits[j]
        f = h ^ q
        if set(np.abs(walsh(f)).tolist()) != {32}: continue
        found += 1
        g = aut(graph(f))
        print(f'try {t}: h+q bent, |Aut| = {g}', flush=True)
        np.save(f'work/bent/hq_seed{seed}_{t}.npy', f)
        if g == '1': print('TRIVIAL GROUP', flush=True)
        if found >= 6: break

if __name__ == '__main__':
    main()
