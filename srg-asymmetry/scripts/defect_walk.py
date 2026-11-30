"""Defect-guided search for 4-vertex-condition graphs with small groups among the relatives of Sp(6,2).
State: a labelled SRG(63,30,13,15).  Move: a random Godsil-McKay switching on a 4-set (spectrum preserved,
so the graph stays strongly regular).  Energy: the 4-vertex defect  sum over edges and over non-edges of
(eps - mean)^2.  Metropolis at temperature T.  Every graph with defect 0 is recorded with |Aut|.
Also tests the refinement form of the conjecture (G4) on asymmetric graphs met along the way:
is the colour refinement driven by (adjacency, eps) discrete?
usage: defect_walk.py seed steps T outprefix"""
import sys, os, random, math, time, subprocess, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sp_walk import setup
import twograph as tg

def eps(A):
    n = len(A); Af = A.astype(np.float32); E = np.zeros((n, n), np.int64)
    for x in range(n):
        nb = np.nonzero(A[x])[0]; C = Af[:, nb]; M = C @ Af[np.ix_(nb, nb)]
        E[x] = np.rint((M * C).sum(1) / 2)
    return E

def defect(A, E):
    n = len(A); iu = np.triu_indices(n, 1); adj = A[iu] == 1; e = E[iu].astype(float)
    a, b = e[adj], e[~adj]
    return float(((a - a.mean()) ** 2).sum() + ((b - b.mean()) ** 2).sum())

def refine_discrete(A, E):
    n = len(A); col = [0] * n
    while True:
        sig = [(col[v], tuple(sorted((int(A[v, w]), int(E[v, w]), col[w]) for w in range(n) if w != v))) for v in range(n)]
        keys = {s: i for i, s in enumerate(sorted(set(sig)))}
        new = [keys[s] for s in sig]
        if len(set(new)) == len(set(col)): return len(set(new)) == n
        col = new

def gm_move(A, rng, nbm, tries=4000):
    n = len(A)
    for _ in range(tries):
        D = rng.sample(range(n), 4)
        sub = [sum(A[d, e] for e in D) for d in D]
        if len(set(sub)) != 1: continue
        dm = sum(1 << d for d in D)
        X = nbm[D[0]] ^ nbm[D[1]] ^ nbm[D[2]] ^ nbm[D[3]]
        if X & ~dm: continue
        cnt = A[:, D].sum(1)
        half = [v for v in range(n) if cnt[v] == 2 and not (dm >> v) & 1]
        if not half: continue
        B = A.copy()
        for v in half:
            for d in D: B[v, d] ^= 1; B[d, v] ^= 1
        return B
    return None

CYCLE = int(os.environ.get("CYCLE", "0"))

def main():
    seed, steps, T, out = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    n, A, _ = setup(3); A = A.astype(np.uint8)
    E = eps(A); D = defect(A, E)
    found = {}; g4 = collections.Counter(); t0 = time.time()
    log = open(out + '.log', 'w')
    for step in range(steps):
        nbm = [int(''.join('1' if A[i, j] else '0' for j in range(n - 1, -1, -1)), 2) for i in range(n)]
        B = gm_move(A, rng, nbm)
        if B is None: continue
        EB = eps(B); DB = defect(B, EB)
        Tc = T if (CYCLE == 0 or step % CYCLE < CYCLE * 3 // 4) else 0.5
        if DB <= D or rng.random() < math.exp(-(DB - D) / Tc):
            A, E, D = B, EB, DB
        if D == 0:
            c = tg.labelg([tg.to_g6(A)])[0]
            if c not in found:
                (o, orb), = tg.dreadnaut_groups([A]); found[c] = o
                log.write(f'step {step}: NEW 4VC graph, |Aut| = {o}, orbits {orb}, {len(found)} found, min {min(found.values())}\n'); log.flush()
                if o == 1:
                    open(out + '_ASYMMETRIC_4VC.g6', 'a').write(c + '\n')
        if step % 25 == 0:
            (o, orb), = tg.dreadnaut_groups([A])
            if o == 1:
                disc = refine_discrete(A, E); g4[disc] += 1
                if not disc:
                    open(out + '_G4_counterexample.g6', 'a').write(tg.to_g6(A) + '\n')
        if step % 200 == 0:
            log.write(f'step {step}: defect {D:.0f}, 4VC graphs found {len(found)} (min |Aut| {min(found.values()) if found else "-"}), '
                      f'asymmetric graphs sampled: refinement discrete {g4[True]}, not {g4[False]}, {time.time()-t0:.0f}s\n'); log.flush()
    log.write('done\n')

if __name__ == '__main__':
    main()
