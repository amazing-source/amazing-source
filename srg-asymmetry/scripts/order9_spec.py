"""Order-9 SDP for srg(2N^2+1, 2N, 1, 2) on the EXACT order-9 parametrisation (order9_exact.py):
standard blocks (order9_sdp.build_blocks, cached), optionally linear spectral blocks with root-vector rows.
Usage: python3 order9_spec.py N exact.pkl [mode: std|spec] [rounds]
"""
import sys, os, pickle, time
import numpy as np
import local_counting as lc
import order9_sdp as o9
import kernel_blocks as kb
import sdp_core as core
from certify_twist import exact_affine


def exact_Y(N, exact_pkl, allkeys):
    E = pickle.load(open(exact_pkl, 'rb'))
    types8, allkeys8, idx8, aff, F, q6, n = exact_affine(N, 8)
    pos = {key: i for i, key in enumerate(allkeys)}
    keys9 = E['keys9']; piv = E['pivots']; free = E['free']; K = E['K']; Y0 = E['Y0']
    assert E['F'] == F and not E['cons']
    nf = len(free); P = F + nf
    Y = np.zeros((len(allkeys), 1 + P))
    for j, key in enumerate(allkeys8):
        c0, cl = aff[j]
        Y[pos[key], 0] = float(c0); Y[pos[key], 1:1 + F] = [float(x) for x in cl]
    for i, c in enumerate(piv):
        row = pos[keys9[c]]
        Y[row, :1 + F] = [float(x) for x in Y0[i]]
        Y[row, 1 + F:] = [-float(x) for x in K[i]]
    for jj, c in enumerate(free):
        Y[pos[keys9[c]], 1 + F + jj] = 1.0
    return Y, pos[q6], n


def main(N, exact_pkl, mode='spec', rounds=300):
    cache = o9.CACHE
    types, allkeys, blocks = pickle.load(open(os.path.join(cache, 'blocks9.pkl'), 'rb'))
    Y, jq, n = exact_Y(N, exact_pkl, allkeys)
    nT = len(allkeys)
    order = np.array([key[0] for key in allkeys])
    ops = core.make_ops(blocks, n, order, nT, None, 'std')
    del blocks
    if mode == 'spec':
        sc = os.path.join(cache, f'spec9_N{N}.pkl')
        if os.path.exists(sc):
            kblocks = pickle.load(open(sc, 'rb'))
        else:
            _, _, kblocks = kb.build_kernel_blocks(N, 9, types=types, kernels=[(1, 0), (0, 1)], smin=1, ext=True)
            pickle.dump(kblocks, open(sc, 'wb'))
        ops += kb.kernel_ops(kblocks, n, order, nT, kernels=[(1, 0), (0, 1)])
        del kblocks
    print(f'N = {N}, order 9 ({mode}): {len(ops)} block operators, {Y.shape[1] - 1} parameters', flush=True)
    Yu, lo, span = core.box_rescale(Y)
    from math import comb
    from scipy.optimize import linprog
    A0 = -Yu[:, 1:]; b0 = Yu[:, 0]
    rs = np.abs(A0).max(1) + np.abs(b0); live = rs > 0
    cq = Yu[jq, 1:] * comb(n, 6); dq = Yu[jq, 0] * comb(n, 6)
    for sense in ('min', 'max'):
        r = linprog(cq if sense == 'min' else -cq, A_ub=A0[live] / rs[live, None], b_ub=b0[live] / rs[live],
                    bounds=[(0, 1)] * (Y.shape[1] - 1), method='highs')
        print(f'  order-9 LP {sense}: n3 = {dq + cq @ r.x:.4f}', flush=True)
    res = core.cutting_plane(Yu, jq, n, ops, rounds=rounds)
    print({k: v[:2] for k, v in res.items()}, flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else 'spec',
         int(sys.argv[4]) if len(sys.argv) > 4 else 300)
