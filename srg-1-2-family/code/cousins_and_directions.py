"""(1) F_3 line-null functions on the archive's 'local family' cousins (degree 2d, lambda=1, mu in {0,2}).
(2) For the F_3-affine coordinates of the 243-graphs: are all local direction sets D(x) projective two-weight
    11-sets with hyperplane intersections {2,5} (as the Golay set)?  And the averaged two-weight inequality
    (n+s)/3 <= tau_c <= (n+r)/3 for every hyperplane c (tau_c = average number of directions at a point in c-perp)."""
import sys, os, glob, itertools, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from graphs import load_edges, lines
from f3embed import nullspace_mod3
from collections import Counter
ARCH = sys.argv[1] if len(sys.argv) > 1 else '/home/user/conway99-map'
COORDS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'f3coords')

def load_matrix(path):
    return np.array([[int(t) for t in l.split()] for l in open(path) if l.strip()], dtype=np.int64)

def K_data(A):
    v = A.shape[0]; L = np.array(lines(A))
    N = np.zeros((len(L), v), dtype=np.int64); N[np.arange(len(L))[:, None], L] = 1
    K, rk = nullspace_mod3(N)
    inj = len({tuple(K[:, x]) for x in range(v)}) == v
    return len(K), inj

print('--- (1) cousins from the archive (not SRGs) ---')
for f in sorted(glob.glob(ARCH + '/explore/cousin_*.txt') + glob.glob(ARCH + '/explore/family_d3_n27_class1.txt') + [ARCH + '/explore/dodeca_x_K3.txt']):
    A = load_matrix(f); d = A.sum(1)[0] // 2
    dk, inj = K_data(A)
    print(f'{os.path.basename(f):28s} v={A.shape[0]:3d} d={d}  dim K={dk:2d}  ev injective={inj}')

print('--- (2) direction sets of the F_3-affine 243-graphs ---')
P = [p for p in itertools.product(range(3), repeat=5) if any(p) and p[next(i for i in range(5) if p[i])] == 1]  # PG(4,3)
H = P  # hyperplanes identified with dual points
def proj(d):
    d = d % 3; i = next(j for j in range(len(d)) if d[j]); return tuple((d * (1 if d[i] == 1 else 2)) % 3)
for f in sorted(glob.glob(ARCH + '/data243/*.edges')):
    name = os.path.basename(f)
    X = np.loadtxt(os.path.join(COORDS, name.replace('.edges', '.F3coords')), dtype=np.int64)
    A = load_edges(f); L = lines(A); v = 243; n = 11; r, s = 4, -5
    D = {x: set() for x in range(v)}
    for a, b, c in L:
        for x, y in ((a, b), (b, c), (c, a), (b, a), (c, b), (a, c)):
            D[x].add(proj(X[y] - X[x]))
    types = Counter()
    for x in range(v):
        spec = tuple(sorted(Counter(sum(1 for d in D[x] if np.dot(h, d) % 3 == 0) for h in H).items()))
        types[spec] += 1
    tau = [np.mean([sum(1 for d in D[x] if np.dot(h, d) % 3 == 0) for x in range(v)]) for h in H]
    ok = all((n + s) / 3 - 1e-9 <= t <= (n + r) / 3 + 1e-9 for t in tau)
    print(f'{name:40s} hyperplane-intersection spectra of D(x): {dict(types)}')
    print(f'{"":40s} tau_c range [{min(tau):.3f}, {max(tau):.3f}]  bound [{(n+s)/3:.0f}, {(n+r)/3:.0f}] holds: {ok}')
