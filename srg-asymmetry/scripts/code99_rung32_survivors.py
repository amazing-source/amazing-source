"""CODE99.md Corollary 10.3: skeleton check for leaves that survive the label filter at m = 18 with W = K (rank 17/18).
Options per label = (e, e') passing the zero filters, the per-vertex bounds of Lemma 10.5, and the R-equation for
every vector of K.  CP-SAT: each label one option, each non-adjacent pair of each star used once, N_x, N_x', K counts,
and the pairwise bound (labels sharing a point: their pi-pairs and pi'-pairs do not both meet).
Usage: python3 scripts/code99_rung32_survivors.py WORKDIR/filter18_log.txt  -> prints a verdict per SURVIVE leaf."""
import sys, os, time
import numpy as np
from ortools.sat.python import cp_model
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from code99_mech import p, nullspace_mod
from code99_pair_relations import star_eqs
from code99_pair_forced import load_data, targets

HERE = os.path.dirname(os.path.abspath(__file__))
MX, MB = load_data(os.path.join(HERE, '..', 'results', 'code99', 'two_star_dfs_all.dat'))
PAIRS = [(a, b) for a in range(12) for b in range(a + 1, 12)]
LABELS = [(a, b) for (a, b) in PAIRS if a // 2 != b // 2]
S2 = np.zeros((2, 24), dtype=np.int64); S2[0, :12] = 1; S2[1, 12:] = 1


def options(mu, nu, phi, Kb):
    Nx, Ny, Kt = targets(mu, nu, phi)
    phinv = [0] * 12
    for P in range(12): phinv[phi[P]] = P
    NA = [e for e in PAIRS if mu[e[0]] != e[1]]; NB = [e for e in PAIRS if nu[e[0]] != e[1]]
    al, be = Kb[:, :12], Kb[:, 12:]
    c = (3 * al + al[:, [P ^ 1 for P in range(12)]] + 3 * be + be[:, [P ^ 1 for P in range(12)]]) % p
    opts = {}
    for L in LABELS:
        P, Q = L; ok = []
        for e in NA:
            if any(Nx[y, S] == 0 for y in L for S in e): continue
            for f in NB:
                if any(Ny[y, S] == 0 for y in L for S in f): continue
                if any(Kt[S, T] == 0 for S in e for T in f): continue
                if np.any((al[:, e[0]] + al[:, e[1]] + be[:, f[0]] + be[:, f[1]] + c[:, P] + c[:, Q]) % p): continue
                inX = lambda S: int(S in e); inY = lambda S: int(S in f)
                bad = any((Pt in L or (Pt ^ 1) in L) and inX(Pt) + inY(Pt) > 1 for Pt in range(12))
                if not bad:
                    for S in L:
                        if (inX(S) + inY(phi[S]) > 1 or inX(mu[S]) + inY(phi[S]) > 1 or inY(S) + inX(phinv[S]) > 1
                                or inY(nu[S]) + inX(phinv[S]) > 1):
                            bad = True; break
                if not bad: ok.append((e, f))
        opts[L] = ok
    return opts, Nx, Ny, Kt, NA, NB


def check(x, b, phi, tl=120):
    mu, nu = MX[x], MB[x][b]
    Kb = nullspace_mod(np.vstack([star_eqs(mu, nu, phi), S2])) % p
    opts, Nx, Ny, Kt, NA, NB = options(mu, nu, phi, Kb)
    if any(len(v) == 0 for v in opts.values()):
        return 'INFEASIBLE(empty after per-vertex bounds)', sum(len(v) for v in opts.values())
    md = cp_model.CpModel()
    Z = {(L, i): md.NewBoolVar('') for L in LABELS for i in range(len(opts[L]))}
    for L in LABELS: md.AddExactlyOne([Z[L, i] for i in range(len(opts[L]))])
    for e in NA:
        vs = [Z[L, i] for L in LABELS for i, (ee, ff) in enumerate(opts[L]) if ee == e]
        if not vs: return 'INFEASIBLE(pair unused)', 0
        md.AddExactlyOne(vs)
    for f in NB:
        vs = [Z[L, i] for L in LABELS for i, (ee, ff) in enumerate(opts[L]) if ff == f]
        if not vs: return 'INFEASIBLE(pair unused)', 0
        md.AddExactlyOne(vs)
    for y in range(12):
        for S in range(12):
            md.Add(sum(Z[L, i] for L in LABELS if y in L for i, (e, f) in enumerate(opts[L]) if S in e) == int(Nx[y, S]))
            md.Add(sum(Z[L, i] for L in LABELS if y in L for i, (e, f) in enumerate(opts[L]) if S in f) == int(Ny[y, S]))
    for S in range(12):
        for T in range(12):
            md.Add(sum(Z[L, i] for L in LABELS for i, (e, f) in enumerate(opts[L]) if S in e and T in f) == int(Kt[S, T]))
    for a, L in enumerate(LABELS):
        for L2 in LABELS[a + 1:]:
            if set(L) & set(L2):
                for i, (e, f) in enumerate(opts[L]):
                    for j, (e2, f2) in enumerate(opts[L2]):
                        if set(e) & set(e2) and set(f) & set(f2):
                            md.AddBoolOr([Z[L, i].Not(), Z[L2, j].Not()])
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 2
    r = s.Solve(md)
    return s.StatusName(r), sum(len(v) for v in opts.values())


if __name__ == '__main__':
    for line in open(sys.argv[1]):
        parts = line.split()
        if parts[-1].startswith('SURVIVE') and parts[-1] == 'SURVIVE':
            x, b, r, ph = int(parts[0]), int(parts[1]), int(parts[2]), parts[3]
            phi = [int(t) for t in ph.strip(',').split(',')]
            t = time.time(); st, nopt = check(x, b, phi)
            print(f'{x} {b} {r} {ph} options={nopt} {st} {time.time() - t:.1f}s', flush=True)
