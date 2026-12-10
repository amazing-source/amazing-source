"""CODE99.md Corollary 10.3: decider for SURVIVE(codimc) leaves at m = 18: the relation space W has codimension c in K (c = 1, 2), unknown.
For every candidate U = ann(W) (dimension c, containing an option functional of every label), restrict each label
to options whose functional lies in U and run the skeleton CP-SAT of survive_check.py.  Dead iff all candidates fail."""
import sys, os, itertools, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from code99_mech import p, rank_mod, nullspace_mod
from code99_pair_relations import star_eqs
from code99_pair_forced import proj
import code99_rung32_survivors as SC
from ortools.sat.python import cp_model


def option_funcs(mu, nu, phi, Kb):
    """Like SC.options but without the K-equation filter; returns per label the list of (e, f, functional)."""
    zero = np.zeros((0, 24), dtype=np.int64)
    opts, Nx, Ny, Kt, NA, NB = SC.options(mu, nu, phi, zero)       # empty K: only the structural filters
    al, be = Kb[:, :12], Kb[:, 12:]
    c = (3 * al + al[:, [P ^ 1 for P in range(12)]] + 3 * be + be[:, [P ^ 1 for P in range(12)]]) % p
    out = {}
    for L, lst in opts.items():
        P, Q = L
        out[L] = [(e, f, tuple(int(t) for t in (al[:, e[0]] + al[:, e[1]] + be[:, f[0]] + be[:, f[1]] + c[:, P] + c[:, Q]) % p))
                  for e, f in lst]
    return out, Nx, Ny, Kt, NA, NB


def in_U(v, basis):
    if not any(v):
        return True
    return rank_mod(np.array(basis + [list(v)]) % p) == len(basis)


def candidates(funcs, c):
    dirsets = []
    for L, lst in funcs.items():
        vs = [v for _, _, v in lst]
        if any(not any(v) for v in vs):
            continue
        dirsets.append({proj(np.array(v)) for v in vs})
    dirsets.sort(key=len)
    cands = []
    if c == 1:
        cand = set(dirsets[0])
        for ds in dirsets[1:]:
            cand &= ds
        return [[list(d)] for d in cand]
    for d1 in dirsets[0]:
        rest = [ds for ds in dirsets[1:] if d1 not in ds]
        for d2 in (rest[0] if rest else [None]):
            basis = [list(d1)] + ([list(d2)] if d2 is not None else [])
            if all(any(in_U(d, basis) for d in ds) for ds in rest[1:]):
                cands.append(basis)
    return cands


def solve_restricted(funcs, basis, Nx, Ny, Kt, NA, NB, tl=60):
    opts = {L: [(e, f) for e, f, v in lst if in_U(v, basis)] for L, lst in funcs.items()}
    if any(not v for v in opts.values()):
        return 'INFEASIBLE(empty)'
    md = cp_model.CpModel(); LAB = SC.LABELS
    Z = {(L, i): md.NewBoolVar('') for L in LAB for i in range(len(opts[L]))}
    for L in LAB: md.AddExactlyOne([Z[L, i] for i in range(len(opts[L]))])
    for e in NA:
        vs = [Z[L, i] for L in LAB for i, (ee, ff) in enumerate(opts[L]) if ee == e]
        if not vs: return 'INFEASIBLE(pair)'
        md.AddExactlyOne(vs)
    for f in NB:
        vs = [Z[L, i] for L in LAB for i, (ee, ff) in enumerate(opts[L]) if ff == f]
        if not vs: return 'INFEASIBLE(pair)'
        md.AddExactlyOne(vs)
    for y in range(12):
        for S in range(12):
            md.Add(sum(Z[L, i] for L in LAB if y in L for i, (e, f) in enumerate(opts[L]) if S in e) == int(Nx[y, S]))
            md.Add(sum(Z[L, i] for L in LAB if y in L for i, (e, f) in enumerate(opts[L]) if S in f) == int(Ny[y, S]))
    for S in range(12):
        for T in range(12):
            md.Add(sum(Z[L, i] for L in LAB for i, (e, f) in enumerate(opts[L]) if S in e and T in f) == int(Kt[S, T]))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 2
    return s.StatusName(s.Solve(md))


if __name__ == '__main__':
    for line in open(sys.argv[1]):
        parts = line.split()
        if not parts[-1].startswith('SURVIVE(codim'):
            continue
        x, b, r, ph = int(parts[0]), int(parts[1]), int(parts[2]), parts[3]
        phi = [int(t) for t in ph.strip(',').split(',')]
        mu, nu = SC.MX[x], SC.MB[x][b]
        Kb = nullspace_mod(np.vstack([star_eqs(mu, nu, phi), SC.S2])) % p
        cmax = (18 - r) // 2
        t = time.time(); verdicts = []
        funcs, Nx, Ny, Kt, NA, NB = option_funcs(mu, nu, phi, Kb)
        for c in range(cmax + 1):
            for basis in (candidates(funcs, c) if c else [[]]):
                verdicts.append(solve_restricted(funcs, basis, Nx, Ny, Kt, NA, NB) if c else
                                SC.check(x, b, phi)[0])
        dead = all(v.startswith('INFEASIBLE') for v in verdicts)
        print(f'{x} {b} {r} {ph} candidates={len(verdicts)} {"DEAD" if dead else "OPEN"} {sorted(set(verdicts))} {time.time() - t:.1f}s',
              flush=True)
