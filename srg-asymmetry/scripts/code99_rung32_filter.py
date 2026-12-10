"""CODE99.md Corollary 10.3: incremental forced-relation filter for the g = 32 rung (m = 18).
Usage: python3 scripts/code99_rung32_filter.py WORKDIR   (WORKDIR holds leaves18_part*.txt from
  ./two_star_dfs_leaves 18 results/code99/two_star_dfs_all.dat results/code99/rung32/partI.txt)
Reads leaves18_part*.txt (LEAF x b r phi), skips already processed lines (state in filter18_state.json),
and appends verdicts to filter18_log.txt.  Verdicts:
  SIGN      a forced count of Lemma 10.5 is negative (configuration impossible)
  EMPTY     W = K forced (r >= 17) and some label has no option
  CODIM1    r in {15,16}: K and every hyperplane excluded
  CODIM2    r = 14: K, every hyperplane and every codim-2 subspace excluded
  SURVIVE   needs the skeleton check (CP-SAT)"""
import os, sys, json, glob, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from code99_mech import p, rank_mod, nullspace_mod
from code99_pair_relations import gram, star_eqs
from code99_pair_forced import load_data, targets, option_vectors, proj

HERE = os.path.dirname(os.path.abspath(__file__))
MX, MB = load_data(os.path.join(HERE, '..', 'results', 'code99', 'two_star_dfs_all.dat'))
S2 = np.zeros((2, 24), dtype=np.int64); S2[0, :12] = 1; S2[1, 12:] = 1
M_RES = 18


def subspace_ok(vecs, codim):
    """Is there a subspace U of K* of dimension <= codim containing, for every label, one option functional?"""
    if any(np.any(np.all(v == 0, axis=1)) for v in vecs if len(v)) and codim == 0:
        pass
    # labels with a zero option impose nothing
    dirsets = []
    for v in vecs:
        if len(v) == 0:
            return False
        if np.any(np.all(v == 0, axis=1)):
            continue
        dirsets.append({proj(row) for row in v})
    if not dirsets:
        return True
    if codim == 0:
        return False
    dirsets.sort(key=len)
    k = len(next(iter(dirsets[0])))
    if codim == 1:
        cand = set(dirsets[0])
        for ds in dirsets[1:]:
            cand &= ds
            if not cand:
                return False
        return True
    # codim 2: U = span(d1, d2); d1 from the smallest set
    def in_span(d, a, b):
        M = np.array([a, b, d]) % p
        return rank_mod(M) <= 2
    for d1 in dirsets[0]:
        rest = [ds for ds in dirsets[1:] if d1 not in ds]
        if not rest:
            return True
        for d2 in rest[0]:
            if all(any(in_span(d, d1, d2) for d in ds) for ds in rest[1:]):
                return True
    return False


PAIRS = [(a, b) for a in range(12) for b in range(a + 1, 12)]
LABELS = [(a, b) for (a, b) in PAIRS if a // 2 != b // 2]


def first_empty(mu, nu, phi, Kb, Nx, Ny, Kt):
    """True as soon as some label has no option satisfying all of K (early exit)."""
    NA = np.array([e for e in PAIRS if mu[e[0]] != e[1]]); NB = np.array([e for e in PAIRS if nu[e[0]] != e[1]])
    al, be = Kb[:, :12], Kb[:, 12:]
    c = (3 * al + al[:, [P ^ 1 for P in range(12)]] + 3 * be + be[:, [P ^ 1 for P in range(12)]]) % p
    aE = (al[:, NA[:, 0]] + al[:, NA[:, 1]]) % p
    bF = (be[:, NB[:, 0]] + be[:, NB[:, 1]]) % p
    kz = ((Kt[NA[:, 0]][:, NB[:, 0]] == 0) | (Kt[NA[:, 0]][:, NB[:, 1]] == 0) |
          (Kt[NA[:, 1]][:, NB[:, 0]] == 0) | (Kt[NA[:, 1]][:, NB[:, 1]] == 0))
    S = (aE[:, :, None] + bF[:, None, :]) % p          # k x 60 x 60
    for (P, Q) in LABELS:
        tgt = (-(c[:, P] + c[:, Q])) % p
        hit = np.all(S == tgt[:, None, None], axis=0) & ~kz
        if not hit.any():
            return True
        okE = np.array([min(Nx[P, a], Nx[P, b], Nx[Q, a], Nx[Q, b]) > 0 for a, b in NA])
        okF = np.array([min(Ny[P, a], Ny[P, b], Ny[Q, a], Ny[Q, b]) > 0 for a, b in NB])
        if not (hit & okE[:, None] & okF[None, :]).any():
            return True
    return False


def verdict(x, b, r, phi):
    mu, nu = MX[x], MB[x][b]
    Nx, Ny, Kt = targets(mu, nu, phi)
    if min(Nx.min(), Ny.min(), Kt.min()) < 0:
        return 'SIGN'
    Kb = nullspace_mod(np.vstack([star_eqs(mu, nu, phi), S2])) % p
    codim = (M_RES - r) // 2          # relations: subspace of K of codimension <= codim
    if codim == 0:
        return 'EMPTY' if first_empty(mu, nu, phi, Kb, Nx, Ny, Kt) else 'SURVIVE'
    vecs = option_vectors(mu, nu, phi, Kb)
    for c in range(codim + 1):
        if subspace_ok(vecs, c):
            return f'SURVIVE(codim{c})'
    return {1: 'CODIM1', 2: 'CODIM2'}.get(codim, f'CODIM{codim}')


def main():
    work = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', 'results', 'code99', 'rung32')
    st_path = os.path.join(work, 'filter18_state.json')
    state = json.load(open(st_path)) if os.path.exists(st_path) else {}
    log = open(os.path.join(work, 'filter18_log.txt'), 'a')
    for f in sorted(glob.glob(os.path.join(work, 'leaves18_part*.txt'))):
        done = state.get(f, 0); lines = open(f).read().split('\n')
        complete = lines[:-1]            # last element may be partial
        for line in complete[done:]:
            if line.startswith('LEAF'):
                _, x, b, r, ph = line.split()
                phi = [int(t) for t in ph.strip(',').split(',')]
                v = verdict(int(x), int(b), int(r), phi)
                log.write(f'{x} {b} {r} {ph} {v}\n')
        state[f] = len(complete)
    log.close(); json.dump(state, open(st_path, 'w'))


if __name__ == '__main__':
    main()
