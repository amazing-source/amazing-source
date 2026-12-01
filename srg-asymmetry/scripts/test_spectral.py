"""(1) Brute-force check of the spectral block formula on a random graph with lambda <= 1, mu <= 2, for an arbitrary
kernel K(u,w) = 1 / u1 / u2 (u = w / u ~ w / u !~ w).
(2) Order-M SDP for N with standard blocks, optionally with spectral blocks (eigenvalues r and s).
Usage: python3 test_spectral.py check M nvert seed
       python3 test_spectral.py sdp N M [spec] [rounds]
"""
import sys, itertools, time
import numpy as np
import local_counting as lc
import order9_sdp as o9
import spectral_blocks as sb
import sdp_core as core
from test_blocks9 import random_local_graph


def check(M, nv, seed):
    types, allkeys, blocks = sb.build_spectral(M, verbose=False)
    idx = {key: i for i, key in enumerate(allkeys)}
    G = random_local_graph(nv, seed)
    z = np.zeros(len(allkeys))
    for m in range(1, M + 1):
        for S in itertools.combinations(range(nv), m):
            sub = [sum(1 << b for b, x in enumerate(S) if (G[u] >> x) & 1) for u in S]
            z[idx[lc.canon(sub, m)[0]]] += 1
    u1, u2 = 0.37, -0.11
    K = np.full((nv, nv), u2)
    for i in range(nv):
        K[i, i] = 1.0
        for j in range(nv):
            if i != j and (G[i] >> j) & 1:
                K[i, j] = u1
    worst = 0.0
    for (t, s, skey), (flags, a, b, T, ce, ca, cn) in blocks.items():
        d = len(flags); fpos = {f: i for i, f in enumerate(flags)}
        Bf = np.zeros((d, d)); np.add.at(Bf, (a, b), (ce + u1 * ca + u2 * cn) * z[T])
        Bd = np.zeros((d, d))
        radj = None if t == 0 else types[t][skey][0]
        for theta in itertools.permutations(range(nv), t):
            if t and any(((G[theta[i]] >> theta[j]) & 1) != ((radj[i] >> j) & 1)
                         for i in range(t) for j in range(i + 1, t)):
                continue
            rest = [x for x in range(nv) if x not in theta]
            ind = np.zeros((d, nv))          # ind[F, u] = number of U of type F containing u
            for U in itertools.combinations(rest, s):
                masks = tuple(sum(1 << i for i, x in enumerate(theta) if (G[u] >> x) & 1) for u in U)
                inner = tuple((G[U[p]] >> U[q]) & 1 for p in range(s) for q in range(p + 1, s))
                f = fpos[o9.canon_flag_raw(masks, inner, s)]
                for u in U:
                    ind[f, u] += 1
            Bd += ind @ K @ ind.T
        err = np.abs(Bf - Bd).max(); worst = max(worst, err)
        if err > 1e-9:
            print(f'  MISMATCH t={t} s={s} {skey}: {err}')
    print(f'spectral formula check: {len(blocks)} blocks, orders <= {M}, max diff {worst}', flush=True)


def sdp(N, M, spec, rounds):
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
    if spec:
        _, _, sblocks = sb.build_spectral(M, verbose=False, types=types_b)
        for which in spec:
            u1, u2 = sb.cos_pair(N, which)
            ops += core.make_ops(sblocks, n, order, nT, None, ('spec', u1, u2))
    print(f'N = {N}, order {M}: {len(ops)} blocks ({"standard" + (" + spectral " + "".join(spec) if spec else "")})',
          flush=True)
    Yu, lo, span = core.box_rescale(Y)
    res = core.cutting_plane(Yu, pos[q6], n, ops, rounds=rounds)
    print({kk: v[:2] for kk, v in res.items()}, flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'check':
        check(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    else:
        N, M = int(sys.argv[2]), int(sys.argv[3])
        spec = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] != '-' else ''
        rounds = int(sys.argv[5]) if len(sys.argv) > 5 else 150
        sdp(N, M, spec, rounds)
