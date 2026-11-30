"""Compare |Aut(Gamma)| with |PAut(C_2)| for binary codes C_2 = row space of A over F_2 (enumerate all codewords)."""
import sys, subprocess, re, itertools, numpy as np, networkx as nx
def load(path): return [nx.to_numpy_array(nx.from_graph6_bytes(l.strip().encode()), dtype=np.int64) for l in open(path) if l.strip()]
def rowbasis2(A):
    rows = [int(''.join(map(str, r)), 2) for r in (A % 2)]; basis = []
    for r in rows:
        for b in basis: r = min(r, r ^ b)
        if r: basis.append(r)
    return basis
def grpsize(n_coords, edges_sets, extra_colour_sizes):
    # vertices 0..n-1 coordinates, then one vertex per set; partition coordinates | sets
    N = n_coords + len(edges_sets)
    adj = [[] for _ in range(N)]
    for j, s in enumerate(edges_sets):
        for i in s: adj[i].append(n_coords + j)
    lines = ' ; '.join(' '.join(map(str, sorted(a))) for a in adj)
    script = f'-a -m\nn={N} g {lines} . f=[0:{n_coords-1}] x\nq\n'
    out = subprocess.run(['dreadnaut'], input=script, capture_output=True, text=True).stdout
    return int(round(float(re.findall(r'grpsize=([0-9.e+]+)', out)[0])))
def aut_graph(A):
    n = len(A); edges = [[j for j in range(n) if A[i, j]] for i in range(n)]
    lines = ' ; '.join(' '.join(map(str, e)) for e in edges)
    out = subprocess.run(['dreadnaut'], input=f'-a -m\nn={n} g {lines} . x\nq\n', capture_output=True, text=True).stdout
    return int(round(float(re.findall(r'grpsize=([0-9.e+]+)', out)[0])))
path = sys.argv[1]; which = [int(x) for x in sys.argv[2].split(',')]
graphs = load(path)
for gi in which:
    A = graphs[gi - 1]; n = len(A); basis = rowbasis2(A); d = len(basis)
    words = set()
    for coeffs in range(1, 1 << d):
        w = 0
        for i in range(d):
            if coeffs >> i & 1: w ^= basis[i]
        words.add(w)
    wts = {}
    for w in words: wts.setdefault(bin(w).count('1'), []).append(w)
    supports = lambda w: [n - 1 - i for i in range(n) if w >> i & 1]
    full = grpsize(n, [supports(w) for w in words], None)
    print(f'#{gi}: n={n}, 2-rank {d}, |Aut(Gamma)| = {aut_graph(A)}, |PAut(C_2)| = {full}, weight distribution {sorted((k, len(v)) for k, v in wts.items())}')
