"""(1) Brute-force check of kernel_blocks on a random graph (any kernel values work for the counting identity).
(2) Order-M SDP: standard + linear spectral blocks + tensor-kernel blocks.
Usage: python3 test_kernels.py check M nvert seed N
       python3 test_kernels.py sdp N M [rounds] [kernels: all|lin|none]
"""
import sys, itertools
import numpy as np
import local_counting as lc
import order9_sdp as o9
import spectral_blocks as sb
import kernel_blocks as kb
import sdp_core as core
from test_blocks9 import random_local_graph


def check(M, nv, seed, N):
    types, allkeys, blocks = kb.build_kernel_blocks(N, M, verbose=False, smin=1)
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
            sets = []
            for U in itertools.combinations(rest, s):
                masks = tuple(sum(1 << i for i, x in enumerate(theta) if (G[u] >> x) & 1) for u in U)
                inner = tuple((G[U[p]] >> U[q]) & 1 for p in range(s) for q in range(p + 1, s))
                sets.append((fpos[o9.canon_flag_raw(masks, inner, s)], U))
            for fa, U in sets:
                for fb, W in sets:
                    ar = sum(Kr[u, w] for u in U for w in W); bs = sum(Ks[u, w] for u in U for w in W)
                    for q, (i, j) in enumerate(kb.KERNELS):
                        Bd[q, fa, fb] += ar ** i * bs ** j
        for q in range(len(kb.KERNELS)):
            Bf = np.zeros((d, d)); np.add.at(Bf, (a, b), V[:, q] * z[T])
            err = np.abs(Bf - Bd[q]).max() / max(1.0, np.abs(Bd[q]).max())
            worst = max(worst, err)
            if err > 1e-9:
                print(f'  MISMATCH t={t} s={s} {skey} kernel {kb.KERNELS[q]}: {err}')
    print(f'kernel formula check: {len(blocks)} blocks x {len(kb.KERNELS)} kernels, orders <= {M}, '
          f'max rel diff {worst}', flush=True)


def sdp(N, M, rounds, mode):
    import flag_sdp as fs
    types, allkeys8, idx8, const8, lin8, q6, pr, n, k = fs.affine_maps(N, M)
    types_b, allkeys, blocks = o9.build_blocks(M, verbose=False)
    pos = {key: i for i, key in enumerate(allkeys)}
    nT = len(allkeys)
    Y = np.zeros((nT, 1 + lin8.shape[1]))
    for j, key in enumerate(allkeys8):
        Y[pos[key], 0] = const8[j]; Y[pos[key], 1:] = lin8[j]
    order = np.array([key[0] for key in allkeys])
    ops = core.make_ops(blocks, n, order, nT, None, 'std')
    if mode in ('lin', 'all'):
        _, _, sblocks = sb.build_spectral(M, verbose=False, types=types_b)
        for which in 'rs':
            u1, u2 = sb.cos_pair(N, which)
            ops += core.make_ops(sblocks, n, order, nT, None, ('spec', u1, u2))
    if mode == 'all':
        _, _, kblocks = kb.build_kernel_blocks(N, M, verbose=False, types=types_b, smin=2)
        ops += kb.kernel_ops(kblocks, n, order, nT, which=[x for x in kb.KERNELS if sum(x) >= 2])
    if mode == 'ext':
        # all kernels (linear included), all s >= 1, with root-vector rows
        _, _, kblocks = kb.build_kernel_blocks(N, M, verbose=False, types=types_b, smin=1, ext=True)
        ops += kb.kernel_ops(kblocks, n, order, nT)
    print(f'N = {N}, order {M}, mode {mode}: {len(ops)} block operators', flush=True)
    Yu, lo, span = core.box_rescale(Y)
    res = core.cutting_plane(Yu, pos[q6], n, ops, rounds=rounds)
    print({kk: v[:2] for kk, v in res.items()}, flush=True)
    return res


if __name__ == '__main__':
    if sys.argv[1] == 'check':
        check(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
    else:
        N, M = int(sys.argv[2]), int(sys.argv[3])
        rounds = int(sys.argv[4]) if len(sys.argv) > 4 else 200
        mode = sys.argv[5] if len(sys.argv) > 5 else 'all'
        sdp(N, M, rounds, mode)
