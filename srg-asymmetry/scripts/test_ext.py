"""Brute-force check of kernel_blocks with root-vector rows (ext=True) on a random graph."""
import sys, itertools
import numpy as np
import local_counting as lc
import order9_sdp as o9
import spectral_blocks as sb
import kernel_blocks as kb
from test_blocks9 import random_local_graph


def main(M, nv, seed, N):
    types, allkeys, blocks = kb.build_kernel_blocks(N, M, verbose=False, smin=1, ext=True)
    idx = {key: i for i, key in enumerate(allkeys)}
    G = random_local_graph(nv, seed)
    z = np.zeros(len(allkeys))
    for m in range(1, M + 1):
        for S in itertools.combinations(range(nv), m):
            sub = [sum(1 << b for b, x in enumerate(S) if (G[u] >> x) & 1) for u in S]
            z[idx[lc.canon(sub, m)[0]]] += 1
    r1, r2 = sb.cos_pair(N, 'r'); s1, s2 = sb.cos_pair(N, 's')

    def kern(c1, c2):
        K = np.full((nv, nv), c2)
        for i in range(nv):
            K[i, i] = 1.0
            for j in range(nv):
                if i != j and (G[i] >> j) & 1:
                    K[i, j] = c1
        return K
    Kr, Ks = kern(r1, r2), kern(s1, s2)
    worst = 0.0
    for (t, s, skey), (flags, a, b, T, V) in blocks.items():
        d = len(flags); fpos = {f: i for i, f in enumerate(flags)}
        radj = None if t == 0 else types[t][skey][0]
        Bd = np.zeros((len(kb.KERNELS), d, d))
        for theta in itertools.permutations(range(nv), t):
            if t and any(((G[theta[i]] >> theta[j]) & 1) != ((radj[i] >> j) & 1)
                         for i in range(t) for j in range(i + 1, t)):
                continue
            rest = [x for x in range(nv) if x not in theta]
            objs = []                        # (flag index, list of vertices, is_root)
            for U in itertools.combinations(rest, s):
                masks = tuple(sum(1 << i for i, x in enumerate(theta) if (G[u] >> x) & 1) for u in U)
                inner = tuple((G[U[p]] >> U[q]) & 1 for p in range(s) for q in range(p + 1, s))
                objs.append((fpos[o9.canon_flag_raw(masks, inner, s)], U))
            for i in range(t):
                if ('root', i) in fpos:
                    objs.append((fpos[('root', i)], (theta[i],)))
            for fa, U in objs:
                for fb, W in objs:
                    ar = sum(Kr[u, w] for u in U for w in W); bs = sum(Ks[u, w] for u in U for w in W)
                    for q, (i, j) in enumerate(kb.KERNELS):
                        Bd[q, fa, fb] += ar ** i * bs ** j
        for q in range(len(kb.KERNELS)):
            Bf = np.zeros((d, d)); np.add.at(Bf, (a, b), V[:, q] * z[T])
            err = np.abs(Bf - Bd[q]).max() / max(1.0, np.abs(Bd[q]).max())
            worst = max(worst, err)
            if err > 1e-9:
                print(f'  MISMATCH t={t} s={s} {skey} kernel {kb.KERNELS[q]}: {err}')
    print(f'extended kernel check: {len(blocks)} blocks, orders <= {M}, max rel diff {worst}', flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
