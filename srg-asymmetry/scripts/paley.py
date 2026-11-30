"""Paley conference matrices and Paley graphs for prime powers q = 1 (mod 4) (q prime, or q = 49)."""
import numpy as np

def field(q):
    """elements 0..q-1 with add/mul tables; q prime or q = 49 (GF(7)[a]/(a^2-3))."""
    if q == 49:
        el = [(a, b) for a in range(7) for b in range(7)]
        idx = {e: i for i, e in enumerate(el)}
        add = np.array([[idx[((x[0]+y[0]) % 7, (x[1]+y[1]) % 7)] for y in el] for x in el])
        mul = np.array([[idx[((x[0]*y[0] + 3*x[1]*y[1]) % 7, (x[0]*y[1] + x[1]*y[0]) % 7)] for y in el] for x in el])
        neg = np.array([idx[((-x[0]) % 7, (-x[1]) % 7)] for x in el])
        return add, mul, neg
    r = np.arange(q)
    return (r[:, None] + r[None, :]) % q, (r[:, None] * r[None, :]) % q, (-r) % q

def chi(q):
    add, mul, neg = field(q)
    sq = set(mul[i, i] for i in range(1, q))
    return np.array([0] + [1 if i in sq else -1 for i in range(1, q)]), add, neg

def paley_graph(q):
    c, add, neg = chi(q)
    A = np.zeros((q, q), dtype=np.uint8)
    for i in range(q):
        for j in range(q):
            if i != j and c[add[i, neg[j]]] == 1: A[i, j] = 1
    return A

def conference(q):
    """symmetric conference matrix of order q+1 (Seidel convention: +1 = non-adjacent)"""
    A = paley_graph(q).astype(int); n = q + 1
    C = np.ones((n, n), int) - np.eye(n, dtype=int)
    C[1:, 1:] = 1 - np.eye(q, dtype=int) - 2 * A
    assert np.array_equal(C @ C, q * np.eye(n, dtype=int)), q
    return C
