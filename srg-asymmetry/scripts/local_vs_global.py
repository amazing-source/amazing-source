"""(1) Compare |Aut(local structure at x)| with |Aut(Gamma)_x|.  Local structure = graph on N(x) plus
the family of mu-sets (one vertex per non-neighbour y, joined to S(y)); computed with dreadnaut using a
colour partition.  Equal orders => every local symmetry extends at x.
(2) At twin vertices: F (pair-pair edge counts / 2-sums) and the antisymmetric block H; checks whether
H^2 = (lam-mu)H + (k-mu)I and whether the support of H is complete (regular two-graph case).
usage: local_vs_global.py file.g6 [indices]"""
import sys, subprocess, collections, numpy as np, networkx as nx

def dread(edges, n, cells):
    txt = f"n={n} g\n" + ";\n".join(' '.join(str(j) for j in sorted(edges[i])) for i in range(n)) + ".\n"
    part = "f=[" + "|".join(",".join(map(str, c)) for c in cells) + "]\n"
    out = subprocess.run(['dreadnaut'], input=('-a -m\n' + txt + part + 'x\n').encode(), capture_output=True).stdout.decode()
    for line in out.split('\n'):
        if 'grpsize=' in line:
            gs = line.split('grpsize=')[1].split(';')[0].strip()
            return int(float(gs)) if 'e' in gs.lower() else int(gs)

def local_order(A, x):
    G = list(np.nonzero(A[x])[0]); D = [y for y in np.nonzero(A[x] == 0)[0] if y != x]
    idx = {v: i for i, v in enumerate(G)}; k = len(G); m = len(D)
    edges = [set() for _ in range(k + m)]
    for a in range(k):
        for b in range(a + 1, k):
            if A[G[a], G[b]]: edges[a].add(b)
    for j, y in enumerate(D):
        for a in range(k):
            if A[G[a], y]: edges[a].add(k + j)
    return dread(edges, k + m, [list(range(k)), list(range(k, k + m))])

def stab_order(A, x):
    n = len(A); edges = [set(np.nonzero(A[i, i + 1:])[0] + i + 1) for i in range(n)]
    return dread(edges, n, [[x], [v for v in range(n) if v != x]])

def twin_check(A, x, lam, mu, k):
    G = np.nonzero(A[x])[0]; D = [y for y in np.nonzero(A[x] == 0)[0] if y != x]
    cls = collections.defaultdict(list)
    for y in D: cls[A[G, y].tobytes()].append(y)
    if set(len(c) for c in cls.values()) != {2}: return None
    pairs = list(cls.values()); p = len(pairs)
    F = np.zeros((p, p)); H = np.zeros((p, p))
    for i, (a, a2) in enumerate(pairs):
        for j, (b, b2) in enumerate(pairs):
            F[i, j] = (A[a, b] + A[a, b2] + A[a2, b] + A[a2, b2]) / 2
            H[i, j] = (A[a, b] - A[a, b2] - A[a2, b] + A[a2, b2]) / 2
    ok = np.allclose(H @ H, (lam - mu) * H + (k - mu) * np.eye(p))
    supp = int((np.abs(H) > 0.5).sum()); return p, ok, supp == p * (p - 1)

def main():
  gs = [l.strip() for l in open(sys.argv[1]) if l.strip()]
  for i in (list(map(int, sys.argv[2:])) or range(1, len(gs) + 1)):
      A = nx.to_numpy_array(nx.from_graph6_bytes(gs[i - 1].encode()), dtype=np.int64); n = len(A)
      k = int(A[0].sum()); A2 = A @ A; lam = int(A2[0, np.nonzero(A[0])[0][0]]); mu = int(A2[0, [v for v in range(1, n) if not A[0, v]][0]])
      res = collections.Counter(); tw = collections.Counter()
      for x in range(n):
          lo, st = local_order(A, x), stab_order(A, x)
          res[('local = global' if lo == st else f'local {lo} > global {st}')] += 1
          t = twin_check(A, x, lam, mu, k)
          if t: tw[t] += 1
      print(f'{sys.argv[1]}#{i}: {dict(res)}; twin vertices (p, H^2=(lam-mu)H+(k-mu)I, H complete): {dict(tw)}', flush=True)

if __name__ == '__main__':
    main()
