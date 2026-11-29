"""Complex character table of a small permutation group given by its element list (Burnside-Dixon,
floating point), and the multiplicity of each irreducible character in a class function."""
import numpy as np, random
import autgroup as ag

def inverse(p):
    q = [0] * len(p)
    for i, x in enumerate(p): q[x] = i
    return tuple(q)

def classes(els, conj=None, seed=0):
    S = set(els); conj = conj or els
    rnd = random.Random(seed)
    if len(conj) > 60: conj = rnd.sample(conj, 60)
    cls, where = [], {}
    for g in els:
        if g in where: continue
        c = {g}; fr = [g]
        while fr:
            new = []
            for x in fr:
                for h in conj:
                    y = ag.mul(ag.mul(h, x), inverse(h))
                    if y not in c: c.add(y); new.append(y)
            fr = new
        idx = len(cls); cls.append(sorted(c))
        for y in c: where[y] = idx
    return cls, where

def char_table(els):
    cls, where = classes(els)
    k = len(cls); order = len(els)
    reps = [c[0] for c in cls]; sizes = np.array([len(c) for c in cls], float)
    N = np.zeros((k, k, k))                 # N[i][j][l] = #{x in C_i : x^-1 z_l in C_j}
    for l, z in enumerate(reps):
        for x in els:
            y = ag.mul(inverse(x), z)
            N[where[x], where[y], l] += 1
    rng = np.random.default_rng(1)
    M = sum(rng.normal() * N[i] for i in range(k))
    vals, vecs = np.linalg.eig(M)
    chars = []
    e = where[tuple(range(len(els[0])))]
    for v in vecs.T:
        w = v / v[e]                         # central character omega_chi(C_l)
        deg2 = order / np.sum(np.abs(w) ** 2 / sizes)
        d = np.sqrt(deg2.real)
        chars.append(w * d / sizes)
    X = np.array(chars)                      # rows: characters, columns: classes
    return cls, where, reps, sizes, X

def multiplicities(X, sizes, values, order):
    """<chi, f> for a class function f (values on class representatives)."""
    return (np.conj(X) * sizes * np.asarray(values)).sum(1).real / order
