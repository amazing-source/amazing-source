"""
Exact Erdős–Rényi asymmetry A(G) at orders near conference orders.
  delete one vertex from a conference graph on N vertices  -> n = N-1, every pair separated by >= n/2-1
  delete two vertices                                       -> n = N-2, separation >= (n-3)/2
  add one vertex to a switched conference graph on N (even) -> n = N+1, separation >= (n-3)/2
target = min over pairs of the separation (an upper bound for A); A(G) = target is certified when
nearsym finds no permutation with mismatch <= 2*target-2 other than the identity, or only ones whose
exact cost is >= target.  usage: extremal_interval.py n  -> prints a certificate line
"""
import sys, os, subprocess, numpy as np, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg, paley
ROOT = tg.ROOT
def seps(A):
    n = len(A); return [int((A[i] != A[j]).sum() - 2 * A[i, j]) for i in range(n) for j in range(i + 1, n)]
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
def certify(A, label):
    n = len(A); t = min(seps(A))
    aut = tg.dreadnaut_groups([A])[0][0]
    if aut != 1: return None
    txt = f"{n}\n" + "\n".join(''.join(map(str, r)) for r in A) + "\n"
    out = subprocess.run([os.path.join(ROOT, 'scripts', 'nearsym' if n <= 40 else 'nearsym64'), str(2 * t - 2), str(n - 1), '3'], input=txt.encode(),
                         capture_output=True, env=dict(os.environ, OMP_NUM_THREADS='1')).stdout.decode()
    perms = [list(map(int, l.split('pi=')[1].split(','))) for l in out.split('\n') if 'pi=' in l]
    res = [l for l in out.split('\n') if l.startswith('RESULT')][0]
    mc = min([cost(A, p) for p in perms] + [t])
    return t, mc, len(perms), res
def main():
    n = int(sys.argv[1]); rng = np.random.default_rng(n); cands = []
    if n in (23, 24): base = tg.read_g6(os.path.join(tg.G6, '25-12-5-6.g6'))[1]
    if n in (27, 28): base = tg.read_g6(os.path.join(tg.G6, '29-14-6-7.g6'))[3]
    if n in (35, 36):
        fam = tg.read_g6(os.path.join(tg.G6, '37-18-8-9.g6')); grp = tg.dreadnaut_groups(fam[:40])
        base = fam[[i for i, g in enumerate(grp) if g[0] == 1][0]]
    if n in (24, 28, 36):
        for y in range(len(base)):
            cands.append((np.delete(np.delete(base, y, 0), y, 1), f'delete vertex {y}'))
    if n in (23, 35):
        for y, z in itertools.combinations(range(len(base)), 2):
            cands.append((np.delete(np.delete(base, [y, z], 0), [y, z], 1), f'delete vertices {y},{z}'))
            if len(cands) > 40: break
    if n in (27, 31, 39, 43, 51, 55, 63):
        q = n - 2; N = q + 1
        if q == 25:                                      # 26-point conference matrix from a (25,12,5,6) descendant
            A25 = tg.read_g6(os.path.join(tg.G6, '25-12-5-6.g6'))[1].astype(int)
            C = np.ones((26, 26), int) - np.eye(26, dtype=int); C[1:, 1:] = 1 - np.eye(25, dtype=int) - 2 * A25
            assert np.array_equal(C @ C, 25 * np.eye(26, dtype=int))
        else:
            C = paley.conference(q)
        for trial in range(20):
            # explicit: z random, s_i = -sign((Cz)_i); new vertex row y = s*z in Seidel convention
            z = rng.choice([-1, 1], N); s = -np.sign(C @ z); y = s * z
            B = ((1 - np.eye(N, dtype=int)) - (s[:, None] * C) * s[None, :]) // 2
            x = ((1 - y) // 2).astype(int)
            A = np.zeros((n, n), dtype=np.uint8); A[:N, :N] = B; A[N, :N] = x; A[:N, N] = x
            cands.append((A, f'switch of conference({N}) plus a vertex'))
    for A, label in cands:
        r = certify(A.astype(np.uint8), label)
        if r is None: continue
        t, mc, k, res = r
        target = n // 2 - 1 if n % 2 == 0 else ((n - 1) // 2 if n % 4 == 1 else (n - 3) // 2)
        if t < target: continue
        print(f'n={n} [{label}] separation {t}, A = {min(t, mc)}, permutations with mism <= {2*t-2}: {k}; {res}', flush=True)
        if mc >= t:
            print(f'CERTIFIED n={n}: A(G) = {t} (Erdős–Rényi maximum for this order: {target})', flush=True)
            out = os.path.join(tg.RES, 'extremal'); os.makedirs(out, exist_ok=True)
            open(os.path.join(out, f'G_{n}.txt'), 'w').write(f"{n}\n" + "\n".join(''.join(map(str, r)) for r in A) + "\n")
            return
    print(f'n={n}: no candidate certified')
if __name__ == '__main__':
    main()
