"""Batch canonical forms: graph6-encode many graphs with numpy and canonicalise them with one nauty-labelg call.

    canon_many(list_of_adjacency_matrices) -> list of canonical graph6 strings (same order)
    g6_encode(A) -> graph6 string of a 0/1 symmetric numpy matrix (n < 63)
"""
import subprocess, tempfile, os
import numpy as np


def g6_encode(A):
    n = len(A)
    assert n < 63
    iu = np.triu_indices(n, 1)
    # graph6 bit order: for j in 1..n-1, for i in 0..j-1: A[i, j]
    order = np.lexsort((iu[0], iu[1]))
    bits = A[iu[0][order], iu[1][order]].astype(np.uint8)
    pad = (-len(bits)) % 6
    bits = np.concatenate([bits, np.zeros(pad, np.uint8)])
    vals = bits.reshape(-1, 6) @ (1 << np.arange(5, -1, -1))
    return chr(n + 63) + ''.join(chr(int(v) + 63) for v in vals)


def canon_g6(strings, chunk=200000):
    out = []
    for s0 in range(0, len(strings), chunk):
        with tempfile.NamedTemporaryFile('w', delete=False, suffix='.g6') as f:
            f.write('\n'.join(strings[s0:s0 + chunk]) + '\n'); name = f.name
        res = subprocess.run(['nauty-labelg', '-q', name], capture_output=True).stdout.decode().split()
        os.unlink(name)
        assert len(res) == len(strings[s0:s0 + chunk])
        out += res
    return out


def canon_many(mats, chunk=200000):
    return canon_g6([g6_encode(A) for A in mats], chunk)


def descendant(S, v):
    """Descendant at v as a 0/1 adjacency matrix (vectorised; same convention as dc_conference_4vc.descendant)."""
    d = S[v].copy(); d[v] = 1
    T = S * d[:, None] * d[None, :]
    keep = np.r_[0:v, v + 1:len(S)]
    D = (1 - T[np.ix_(keep, keep)]) // 2
    np.fill_diagonal(D, 0)
    return D


def classify(get_seidel, count, roots):
    """Group Seidel matrices get_seidel(0..count-1) into two-graphs: two give the same two-graph iff a descendant at
    one of the given roots of one is isomorphic to such a descendant of the other (a descendant determines its
    two-graph).  Only graph6 strings are kept in memory.  Returns a list of classes (lists of indices)."""
    strings = []
    for i in range(count):
        S = get_seidel(i)
        strings += [g6_encode(descendant(S, r)) for r in roots]
    can = canon_g6(strings)
    k = len(roots)
    parent = {}

    def find(x):
        while parent.setdefault(x, x) != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for i in range(count):
        cs = can[i * k:(i + 1) * k]
        for c in cs[1:]:
            ra, rb = find(cs[0]), find(c)
            if ra != rb:
                parent[ra] = rb
    groups = {}
    for i in range(count):
        groups.setdefault(find(can[i * k]), []).append(i)
    return list(groups.values())


if __name__ == '__main__':
    import networkx as nx
    rng = np.random.default_rng(0)
    for n in (5, 17, 41, 53):
        A = (rng.random((n, n)) < 0.5).astype(np.int64); A = np.triu(A, 1); A = A + A.T
        ref = nx.to_graph6_bytes(nx.from_numpy_array(A), header=False).decode().strip()
        assert g6_encode(A) == ref, (n, g6_encode(A), ref)
    P = rng.permutation(53)
    c = canon_many([A, A[np.ix_(P, P)]])
    print('graph6 encoder matches networkx; canonical forms of a graph and a relabelling agree:', c[0] == c[1])
