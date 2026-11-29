"""Automorphism group generators (dreadnaut) and element enumeration for small groups."""
import subprocess, random
import numpy as np

def generators(A):
    n = len(A)
    rows = [f"{i}:" + ' '.join(map(str, np.nonzero(A[i, i + 1:])[0] + i + 1)) for i in range(n)]
    inp = f"n={n} g\n" + ';\n'.join(rows) + ".\nx\n"
    out = subprocess.run(['dreadnaut'], input=inp.encode(), capture_output=True).stdout.decode()
    lines, cur = [], ''
    for l in out.split('\n'):
        if l.startswith('('):
            if cur: lines.append(cur)
            cur = l.strip()
        elif l.startswith('   ') and cur:
            cur += ' ' + l.strip()
        else:
            if cur: lines.append(cur); cur = ''
    if cur: lines.append(cur)
    gens = []
    for l in lines:
        p = list(range(n))
        for cyc in l.replace(')', '').split('('):
            c = [int(x) for x in cyc.split()]
            for i in range(len(c)): p[c[i]] = c[(i + 1) % len(c)]
        gens.append(tuple(p))
    return gens

def mul(p, q):          # (p*q)(x) = p(q(x))
    return tuple(p[i] for i in q)

def elements(gens, n, cap=30000, samples=4000, seed=1):
    """All group elements if the group has at most cap elements, else a random sample."""
    e = tuple(range(n)); seen = {e}; frontier = [e]
    while frontier and len(seen) <= cap:
        new = []
        for x in frontier:
            for g in gens:
                y = mul(g, x)
                if y not in seen: seen.add(y); new.append(y)
        frontier = new
    if len(seen) <= cap and not frontier: return list(seen), True
    rnd = random.Random(seed); out = []; x = e
    for _ in range(samples):
        for _ in range(20): x = mul(rnd.choice(gens), x)
        out.append(x)
    return out, False
