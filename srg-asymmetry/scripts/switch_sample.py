"""
Exact Erdős–Rényi asymmetry of random switchings of conference two-graphs on 26 points.
Bases: descendants #2 (T26.1), #3 (T26.2), #10 (T26.3), #15 (T26.4) of (25,12,5,6), with the
deleted point restored as an isolated vertex.  For every switching all transposition costs are 12,
so A(G) = 12 unless some permutation has mism <= 22 and exact cost <= 11; nearsym lists them all.
usage: switch_sample.py SAMPLES SEED  -> results/switch26.csv
"""
import sys, os, csv, subprocess, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg
from concurrent.futures import ThreadPoolExecutor
ROOT = tg.ROOT
def cost(A, perm):
    n = len(A); seen = set(); tot = 0
    for i in range(n):
        for j in range(i + 1, n):
            if (i, j) in seen: continue
            e = L = 0; a, b = i, j
            while (min(a, b), max(a, b)) not in seen:
                seen.add((min(a, b), max(a, b))); e += int(A[a, b]); L += 1; a, b = perm[a], perm[b]
            tot += min(e, L - e)
    return tot
def run(job):
    base, t, B = job
    txt = '26\n' + '\n'.join(''.join(map(str, r)) for r in B) + '\n'
    out = subprocess.run([os.path.join(ROOT, 'scripts', 'nearsym'), '22', '25', '3'], input=txt.encode(),
                         capture_output=True, env=dict(os.environ, OMP_NUM_THREADS='1')).stdout.decode()
    sols = [l for l in out.split('\n') if 'pi=' in l]
    res = [l for l in out.split('\n') if l.startswith('RESULT')][0]
    perms = [list(map(int, l.split('pi=')[1].split(','))) for l in sols]
    mism = [int(l.split('mism=')[1].split()[0]) for l in sols]
    costs = [cost(B, p) for p in perms]
    autos = sum(1 for m in mism if m == 0)
    A = min([12] + costs)
    return base, t, int(B.sum()) // 2, len(set(B.sum(1).tolist())), len(sols), autos, min(mism) if mism else '', min(costs) if costs else '', A
def main():
    samples, seed = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed)
    mats = tg.read_g6(os.path.join(tg.G6, '25-12-5-6.g6')); jobs = []
    for base in (2, 3, 10, 15):
        A = mats[base - 1].astype(int); S = np.ones((26, 26), int) - np.eye(26, dtype=int)
        S[1:, 1:] = 1 - np.eye(25, dtype=int) - 2 * A
        assert np.array_equal(S @ S, 25 * np.eye(26, dtype=int))
        for t in range(samples + 1):
            s = np.ones(26, int) if t == 0 else rng.choice([-1, 1], 26)
            Sp = (s[:, None] * S) * s[None, :]; jobs.append((base, t, ((1 - np.eye(26, dtype=int)) - Sp) // 2))
    with ThreadPoolExecutor(2) as ex, open(os.path.join(tg.RES, 'switch26.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['base', 'sample', 'edges', 'distinct_degrees', 'perms_mism_le_22', 'automorphisms', 'min_mism', 'min_cost', 'A'])
        for r in ex.map(run, jobs): w.writerow(r); f.flush()
if __name__ == '__main__':
    main()
