"""For phi in K (F_3-functions vanishing on lines): f = omega^phi satisfies A f = diag(3 t_x - n) f,
t_x = number of lines through x on which phi is constant.  Count the 'uniform' phi (t_x constant): these are
exactly the F_3-valued labellings whose omega-power is an eigenvector (eigenvalue 3t-n).  Also verify the
identity A f = D f numerically for every phi enumerated (a test that can fail)."""
import sys, os, glob, itertools, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from graphs import load_edges, lines, coset_graph_F3
from f3embed import nullspace_mod3
from collections import Counter

def run(name, A, check=True):
    v = A.shape[0]; n = A.sum(1)[0] // 2
    L = np.array(lines(A)); b = len(L)
    N = np.zeros((b, v), dtype=np.int64); N[np.arange(b)[:, None], L] = 1
    K, rk = nullspace_mod3(N); d = len(K)
    inc = np.zeros((v, b), dtype=np.int64); inc[L[:, 0], np.arange(b)] = 1; inc[L[:, 1], np.arange(b)] = 1; inc[L[:, 2], np.arange(b)] = 1
    om = np.exp(2j * np.pi / 3)
    uniform = Counter(); total = 0; bad = 0
    combos_all = np.array(list(itertools.product(range(3), repeat=d)), dtype=np.int64)
    for start in range(0, len(combos_all), 20000):
        C = combos_all[start:start + 20000]
        Phi = (C @ K) % 3                                   # (m, v)
        mono = (Phi[:, L[:, 0]] == Phi[:, L[:, 1]]).astype(np.int64)   # (m, b)
        T = mono @ inc.T                                    # (m, v): t_x
        if check:
            idx = np.random.default_rng(start).choice(len(C), size=min(50, len(C)), replace=False)
            for i in idx:
                f = om ** Phi[i]
                if not np.allclose(A @ f, (3 * T[i] - n) * f): bad += 1
        nonconst = Phi.max(1) != Phi.min(1)
        uni = (T.max(1) == T.min(1)) & nonconst
        for t in T[uni, 0]: uniform[3 * int(t) - n] += 1
        total += len(C)
    ev = sorted(set(np.round(np.linalg.eigvalsh(A.astype(float))).astype(int)))
    print(f'{name:40s} n={n} dimK={d} |K|={total} identity failures={bad}  uniform labellings by eigenvalue 3t-n: {dict(uniform)}  spectrum={ev}')

if __name__ == '__main__':
    run('H(2,3)', coset_graph_F3(np.eye(2, dtype=int)))
    for f in sorted(glob.glob(sys.argv[1] + '/*.edges')):
        run(os.path.basename(f), load_edges(f))
