"""Double-circulant conference two-graphs on p + 1 points and the 4-vertex condition (Conjecture S test).

Points: oo, 0, x_i, y_i (i in Z_m, m = (p-1)/2).  The cyclic group i -> i+1 fixes oo and 0.  Seidel matrix
(normalised at oo, adjacency = -1 convention irrelevant here):
    S(oo,0) = S(oo,x_i) = S(oo,y_i) = 1,  S(0,x_i) = 1,  S(0,y_i) = -1,
    S(x_i,x_j) = a_{j-i},  S(y_i,y_j) = -a_{j-i},  S(x_i,y_j) = b_{j-i},
with a symmetric, a_0 = 0, sum a = -1, sum b = 0.  S^2 = pI  <=>  P_a(s) + P_b(s) = -2 for s != 0, i.e. the power
spectra satisfy |a^(w)|^2 + |b^(w)|^2 = p for w != 0.  Paley(p) is one solution.
For p prime the descendants are conference graphs of prime order, rigid at every prime (FOUR_VERTEX.md 9.14),
so a descendant with the 4-vertex condition and trivial group would refute Conjecture S.
Usage: python3 dc_conference_4vc.py p [symb]      (symb: restrict b to symmetric sequences)
"""
import sys, itertools, collections, subprocess
import numpy as np
import networkx as nx
from fourvc_scan import eps_matrix


def sym_sequences(m, zero_first, total):
    """symmetric +-1 sequences of length m (m even) with s_0 = 0 if zero_first, and given sum."""
    half = m // 2
    out = []
    for bits in itertools.product((1, -1), repeat=half + (0 if zero_first else 1)):
        s = np.zeros(m, np.int64)
        if zero_first:
            vals = bits
        else:
            s[0] = bits[0]; vals = bits[1:]
        for i in range(1, half + 1):
            s[i] = vals[i - 1]; s[m - i] = vals[i - 1]
        if s.sum() == total:
            out.append(s)
    return np.array(out)


def all_sequences(m, total):
    out = []
    for pos in itertools.combinations(range(m), (m + total) // 2):
        s = -np.ones(m, np.int64); s[list(pos)] = 1; out.append(s)
    return np.array(out)


def psd(X):
    return np.round(np.abs(np.fft.fft(X, axis=1)) ** 2, 6)


def seidel(p, a, b):
    m = (p - 1) // 2; n = p + 1
    S = np.zeros((n, n), np.int64)
    oo, z = 0, 1
    X = lambda i: 2 + i % m
    Y = lambda i: 2 + m + i % m
    S[oo, z] = S[z, oo] = 1
    for i in range(m):
        S[oo, X(i)] = S[X(i), oo] = 1; S[oo, Y(i)] = S[Y(i), oo] = 1
        S[z, X(i)] = S[X(i), z] = 1; S[z, Y(i)] = S[Y(i), z] = -1
        for j in range(m):
            S[X(i), X(j)] = a[(j - i) % m]; S[Y(i), Y(j)] = -a[(j - i) % m]
            S[X(i), Y(j)] = b[(j - i) % m]; S[Y(j), X(i)] = b[(j - i) % m]
    return S


def descendant(S, v):
    n = len(S); d = S[v].copy(); d[v] = 1
    T = S * d[:, None] * d[None, :]           # switch so that row v is all +1
    keep = [u for u in range(n) if u != v]
    return ((1 - T[np.ix_(keep, keep)]) // 2 - np.eye(n - 1, dtype=np.int64) * 0).astype(np.int64) * (1 - np.eye(n - 1, dtype=np.int64))


def canon(A):
    g = nx.to_graph6_bytes(nx.from_numpy_array(A), header=False).decode().strip()
    return subprocess.run(['nauty-labelg', '-q'], input=(g + '\n').encode(), capture_output=True).stdout.decode().strip()


def aut_order(A):
    n = len(A)
    txt = f"n={n} g\n" + ";\n".join(' '.join(str(j) for j in range(i + 1, n) if A[i, j]) for i in range(n)) + ".\n"
    out = subprocess.run(['dreadnaut'], input=('-m\n' + txt + 'x\n').encode(), capture_output=True).stdout.decode()
    for line in out.splitlines():
        if 'grpsize' in line:
            return line.split('grpsize=')[1].split(';')[0]
    return '?'


def is4vc(A):
    n = len(A); E = eps_matrix(A); iu = np.triu_indices(n, 1); adj = A[iu] == 1
    return len(set(E[iu][adj].tolist())) == 1 and len(set(E[iu][~adj].tolist())) == 1


def main(p, symb=False):
    m = (p - 1) // 2
    assert m % 2 == 0
    As = sym_sequences(m, True, -1)
    Bs = sym_sequences(m, False, 0) if symb else all_sequences(m, 0)
    PA, PB = psd(As), psd(Bs)
    okA = (PA[:, 1:] <= p + 1e-6).all(1)
    As, PA = As[okA], PA[okA]
    table = collections.defaultdict(list)
    for j, row in enumerate(PB):
        table[tuple(row[1:])].append(j)
    sols = []
    for i, row in enumerate(PA):
        key = tuple(np.round(p - row[1:], 6))
        for j in table.get(key, []):
            sols.append((As[i], Bs[j]))
    print(f'p = {p}: {len(As)} sequences a, {len(Bs)} sequences b, {len(sols)} solution pairs', flush=True)
    seen = {}
    for a, b in sols:
        S = seidel(p, a, b)
        assert (S @ S == p * np.eye(p + 1, dtype=np.int64)).all()
        D = descendant(S, 0)                   # descendant at oo
        c = canon(D)
        if c in seen:
            continue
        seen[c] = (a, b, S)
    print(f'  {len(seen)} two-graphs up to isomorphism of the descendant at oo', flush=True)
    found = []
    for c, (a, b, S) in seen.items():
        reps = [0, 1, 2, 2 + m]                # oo, 0, x_0, y_0 (C_m-orbit representatives)
        info = []
        for v in reps:
            D = descendant(S, v)
            fv = is4vc(D)
            info.append((v, fv, aut_order(D) if fv else None))
        any4 = [x for x in info if x[1]]
        print(f'  two-graph a={a.tolist()} b={b.tolist()}: 4VC at {[x[0] for x in any4]}, groups {[x[2] for x in any4]}',
              flush=True)
        found.append((a, b, info))
    return found


if __name__ == '__main__':
    main(int(sys.argv[1]), len(sys.argv) > 2 and sys.argv[2] == 'symb')
