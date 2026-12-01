"""Shared machinery: sparse block operators and a Kelley cutting-plane loop over an affine parametrisation
y = Yu @ (1, u), u in [0,1]^P."""
import time
from math import comb
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog


def std_op(block, n, order, nT):
    flags, a, b, T, c = block[:5]
    return _op(len(flags), a, b, T, c.astype(float), n, order, nT, block_t_s=None)


def _op(d, a, b, T, w, n, order, nT, block_t_s=None):
    return d, a, b, T, w


def make_ops(blocks, n, order, nT, tsum, kind='std', u=None):
    """blocks: dict (t, s, skey) -> arrays.  kind 'std' uses counts c; kind ('spec', u1, u2) uses c_eq + u1 c_adj + u2 c_non.
    Returns list of (key, d, S) with vec(M) = S @ y (M scaled by 1/C(n, t+2s))."""
    ops = []
    for (t, s, skey), blk in blocks.items():
        flags, a, b, T = blk[:4]
        d = len(flags)
        if kind == 'std':
            w = blk[4].astype(float)
        else:
            _, u1, u2 = kind
            w = blk[4] + u1 * blk[5] + u2 * blk[6]
        zf = np.array([comb(n, int(order[j])) / comb(n, t + 2 * s) for j in T]) if len(T) else np.zeros(0)
        vals = w * zf
        S = sp.csr_matrix((vals, (a.astype(np.int64) * d + b, T)), shape=(d * d, nT))
        S = (S + sp.csr_matrix((vals, (b.astype(np.int64) * d + a, T)), shape=(d * d, nT))) * 0.5
        S.eliminate_zeros()
        if S.nnz == 0:
            continue
        ops.append(((kind if kind == 'std' else kind[0], t, s, skey), d, S))
    return ops


def box_rescale(Y):
    """Y: nT x (1+P) affine map of densities.  Returns Yu (rescaled to the LP box of y >= 0), lo, span."""
    P = Y.shape[1] - 1
    A_ub = -Y[:, 1:]; b_ub = Y[:, 0]
    rs = np.abs(A_ub).max(1) + np.abs(b_ub)
    live = rs > 1e-11 * rs.max()
    A_ub = A_ub[live] / rs[live, None]; b_ub = b_ub[live] / rs[live]
    lo = np.zeros(P); hi = np.zeros(P)
    for i in range(P):
        c = np.zeros(P); c[i] = 1
        r1 = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * P, method='highs')
        r2 = linprog(-c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * P, method='highs')
        assert r1.status == 0 and r2.status == 0, (i, r1.message, r2.message)
        lo[i], hi[i] = r1.fun, -r2.fun
    span = np.where(hi - lo > 1e-12, hi - lo, 1.0)
    Yu = np.zeros_like(Y)
    Yu[:, 0] = Y[:, 0] + Y[:, 1:] @ lo
    Yu[:, 1:] = Y[:, 1:] * span
    return Yu, lo, span


def cutting_plane(Yu, jq, n, ops, rounds=200, senses=('min', 'max'), verbose=True, tol=1e-9, maxcuts=3,
                  extra_A=None, extra_b=None, log_every=5, record=None):
    nT, P1 = Yu.shape; P = P1 - 1
    A0 = -Yu[:, 1:]; b0 = Yu[:, 0].copy()
    rs = np.abs(A0).max(1) + np.abs(b0)
    live = rs > 1e-11 * rs.max()
    A0 = A0[live] / rs[live, None]; b0 = b0[live] / rs[live]
    if extra_A is not None:
        A0 = np.vstack([A0, extra_A]); b0 = np.concatenate([b0, extra_b])
    cq = Yu[jq, 1:] * comb(n, 6); dq = Yu[jq, 0] * comb(n, 6)
    # scale each block by the magnitude of its terms BEFORE cancellation (|S| |Yu|); a block that is identically
    # zero then shows only rounding-level eigenvalues and produces no cuts
    absY = np.abs(Yu)
    scs = []; keep = []
    for key, d, S in ops:
        mag = (abs(S) @ absY).max()
        val_ = np.abs(S @ Yu).max()
        if mag == 0 or val_ < 1e-10 * mag:
            continue                                   # identically zero block (up to rounding)
        scs.append(mag); keep.append((key, d, S))
    if verbose and len(keep) < len(ops):
        print(f'  dropped {len(ops) - len(keep)} identically-zero blocks', flush=True)
    ops = keep
    res = {}
    for sense in senses:
        cuts_A, cuts_b = [], []
        t0 = time.time(); val = None
        for rnd in range(rounds):
            A = np.vstack([A0] + cuts_A) if cuts_A else A0
            b = np.concatenate([b0, np.array(cuts_b)]) if cuts_b else b0
            r = linprog(cq if sense == 'min' else -cq, A_ub=A, b_ub=b, bounds=[(0, 1)] * P, method='highs')
            if r.status != 0:
                if verbose:
                    print(f'  {sense}: LP status {r.status}: {r.message}', flush=True)
                res[sense] = ('infeasible' if r.status == 2 else 'status %d' % r.status, None, None); break
            u = r.x; val = dq + cq @ u
            y = Yu @ np.concatenate(([1.0], u))
            added = 0; worst = 0.0; wkey = None
            for (key, d, S), sc in zip(ops, scs):
                Mx = (S @ y).reshape(d, d) / sc
                w, V = np.linalg.eigh(Mx)
                if w[0] < worst:
                    worst, wkey = w[0], key
                neg = np.where(w < -tol)[0]
                for e in neg[:maxcuts]:
                    v = V[:, e]
                    g = S.T @ np.kron(v, v) / sc
                    row = g @ Yu
                    nr = np.abs(row).max()
                    ref = (np.abs(g) @ absY).max()
                    if nr <= 1e-10 * ref:
                        continue                       # cut is zero up to rounding
                    cuts_A.append((-row[1:] / nr)[None, :]); cuts_b.append(row[0] / nr); added += 1
                    if record is not None:
                        record.append((sense, key, v.copy()))
            if verbose and (rnd % log_every == 0 or added == 0):
                print(f'  {sense} round {rnd}: n3 = {val:.3f}, worst eig {worst:.2e} at {wkey[:3] if wkey else None}, '
                      f'cuts {len(cuts_b)} ({time.time() - t0:.0f}s)', flush=True)
            if added == 0:
                res[sense] = ('converged', val, u); break
        else:
            res[sense] = ('rounds exhausted (valid outer bound)', val, u)
    return res
