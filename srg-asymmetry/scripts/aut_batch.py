"""|Aut| of every graph in a graph6 file, with one dreadnaut process; plus 4VC flag."""
import sys, gzip, subprocess, re, numpy as np, networkx as nx
from collections import Counter
def graphs(path):
    op = gzip.open if path.endswith('.gz') else open
    for l in op(path, 'rt'):
        if l.strip(): yield nx.from_graph6_bytes(l.strip().encode())
def fourvc(G):
    A = nx.to_numpy_array(G, dtype=np.int64); n = len(A); e = {0: set(), 1: set()}
    for x in range(n):
        for y in range(x + 1, n):
            c = np.nonzero(A[x] & A[y])[0]; e[int(A[x, y])].add(int(A[np.ix_(c, c)].sum()))
            if len(e[0]) > 1 or len(e[1]) > 1: return False
    return True
path = sys.argv[1]; Gs = list(graphs(path)); script = ['-a -m']
for G in Gs:
    n = G.number_of_nodes(); adj = ' ; '.join(' '.join(str(j) for j in sorted(G[i]) if j > i) for i in range(n))
    script.append(f'n={n} g {adj} . x')
out = subprocess.run(['dreadnaut'], input='\n'.join(script) + '\nq\n', capture_output=True, text=True).stdout
sizes = re.findall(r'grpsize=([0-9.e+]+)', out)
assert len(sizes) == len(Gs), (len(sizes), len(Gs))
sizes = [int(round(float(s))) for s in sizes]
dist = Counter(sizes)
fv = [i + 1 for i, G in enumerate(Gs) if fourvc(G)] if len(Gs) <= 7000 else 'skipped'
print(f'{path.split("/")[-1]}: {len(Gs)} graphs; |Aut| distribution (smallest 8): {sorted(dist.items())[:8]}; trivial group: {dist.get(1, 0)}; 4VC graphs: {fv} (their |Aut|: {[sizes[i-1] for i in fv] if isinstance(fv, list) else ""})')
