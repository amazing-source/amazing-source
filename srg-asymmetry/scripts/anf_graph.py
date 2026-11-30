"""Given Boolean functions as ANF monomial lists (one function per line: name: 123+145+..., digits = variable
indices; '0' denotes variable 10 when indices are 1..10, or pass --zero for 0..9 indexing), check bentness and
degree, build Gamma_f (x~y iff f(x+y)+f(x)+f(y)=1 on F_2^n \\ {0}) and report |Aut| via dreadnaut.
usage: anf_graph.py file [--zero]"""
import sys, re, subprocess, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from bent_perturb import walsh, aut

def parse(expr, zero):
    mons = []
    for t in re.split(r'\s*\+\s*', expr.strip()):
        if not t: continue
        if t == '1': mons.append(()); continue
        idx = [int(c) for c in re.findall(r'\d', t)]
        if not zero: idx = [9 if i == 0 else i - 1 for i in idx]
        mons.append(tuple(idx))
    return mons

def main():
    zero = '--zero' in sys.argv; n = 10; N = 1 << n
    for line in open(sys.argv[1]):
        if ':' not in line: continue
        name, expr = line.split(':', 1); mons = parse(expr, zero)
        x = np.arange(N)
        f = np.zeros(N, dtype=np.int64)
        for m in mons:
            t = np.ones(N, dtype=np.int64)
            for i in m: t &= (x >> i) & 1
            f ^= t
        deg = max(len(m) for m in mons)
        w = walsh(f); bent = set(np.abs(w).tolist()) == {32}
        if not bent or f[0]: print(name.strip(), 'bent' if bent else 'NOT bent', 'f(0)=', f[0]); continue
        idx = np.arange(N)
        A = (f[np.bitwise_xor.outer(idx, idx)] ^ f[:, None] ^ f[None, :]).astype(np.int64)[1:, 1:]
        np.fill_diagonal(A, 0)
        print(f'{name.strip()}: degree {deg}, {len(mons)} monomials, bent, |Aut(Gamma_f)| = {aut(A)}', flush=True)

if __name__ == '__main__':
    main()
