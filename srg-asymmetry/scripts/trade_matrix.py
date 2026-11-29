"""
Trade spectrum of a family: for every pair of graphs G_i, G_j (i <= j, symmetric ones included)
list all bijections pi with 0 < #{pairs: A_i(u,v) != A_j(pi u, pi v)} <= T, i.e. every way of
turning G_i into a copy of G_j by changing at most T pairs.  For i = j these are the
near-symmetries that are not automorphisms.  For each one the rank of the trade matrix
Delta = pi^-1(A_j) - A_i is recorded (rank 2 = a set swap).

usage: trade_matrix.py FAMILY T [WORKERS]   ->  results/trades_FAMILY.csv
"""
import sys, os, csv, subprocess, itertools, collections, multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg
BIN = os.path.join(tg.ROOT, 'scripts', 'trade')

def txt(A): return f"{len(A)}\n" + "\n".join(''.join(map(str, r)) for r in A) + "\n"

def work(args):
    i, j, Ai, Aj, T = args
    env = dict(os.environ, OMP_NUM_THREADS='1')
    out = subprocess.run([BIN, str(T)], input=(txt(Ai) + txt(Aj)).encode(), capture_output=True, env=env).stdout.decode()
    sols = sorted(set(l for l in out.split('\n') if l.startswith('SOL')))
    hist = collections.Counter(); autos = 0
    for l in sols:
        m = int(l.split('mism=')[1].split()[0])
        if m == 0: autos += 1; continue
        p = np.array(list(map(int, l.split('pi=')[1].split(','))))
        D = Aj[np.ix_(p, p)].astype(int) - Ai.astype(int)
        hist[(m, int(np.linalg.matrix_rank(D)))] += 1
    return i, j, autos, hist

def main():
    fam, T = sys.argv[1], int(sys.argv[2]); workers = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    mats = tg.read_g6(os.path.join(tg.G6, fam + '.g6')); grp = tg.dreadnaut_groups(mats); N = len(mats)
    jobs = [(i, j, mats[i], mats[j], T) for i in range(N) for j in range(i, N)]
    path = os.path.join(tg.RES, f'trades_{fam}.csv')
    with open(path, 'w', newline='') as f, mp.Pool(workers) as pool:
        w = csv.writer(f); w.writerow(['family', 'i', 'j', 'aut_i', 'aut_j', 'T', 'isomorphisms', 'min_trade', 'trades(size:rank:count)'])
        done = 0
        for i, j, autos, hist in pool.imap_unordered(work, jobs, chunksize=1):
            mm = min((m for m, r in hist), default='')
            w.writerow([fam, i + 1, j + 1, grp[i][0], grp[j][0], T, autos, mm, ' '.join(f"{m}:{r}:{c}" for (m, r), c in sorted(hist.items()))])
            f.flush(); done += 1
            if done % 100 == 0: print(f"  {fam}: {done}/{len(jobs)}", flush=True)
    print(fam, 'done', len(jobs), 'pairs')

if __name__ == '__main__':
    main()
