"""Generate graphs with every separation >= t by tabu search (septabu) and certify A(G) >= t.
usage: tabu_certify.py n t seconds [seed]
Each solution found is tested: asymmetric (dreadnaut), then nearsym with T = 2t-2; certified when every
listed permutation costs >= t.  Prints one line per solution and stops at the first certificate.
"""
import sys, os, subprocess, numpy as np, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg
from extremal_interval import cost
R = tg.ROOT

def main():
    n, t, secs = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]); seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    b = n - 2 - 2 * t
    p = subprocess.Popen([os.path.join(R, 'scripts', 'septabu'), str(n), str(b), str(seed), '400000000000', '100000', '30000'],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    t0 = time.time(); k = 0; stats = {'sym': 0, 'near': 0}
    while time.time() - t0 < secs:
        line = p.stdout.readline()
        if not line: break
        if not line.startswith('FOUND'): continue
        rows = [p.stdout.readline().strip() for _ in range(n)]
        A = np.array([[int(c) for c in r] for r in rows], dtype=np.uint8); k += 1
        aut = tg.dreadnaut_groups([A])[0][0]
        if aut != 1: stats['sym'] += 1; continue
        txt = f"{n}\n" + "\n".join(rows) + "\n"
        out = subprocess.run([os.path.join(R, 'scripts', 'nearsym'), str(2 * t - 2), str(n - 1), '3'], input=txt.encode(),
                             capture_output=True, env=dict(os.environ, OMP_NUM_THREADS='1')).stdout.decode()
        perms = [list(map(int, l.split('pi=')[1].split(','))) for l in out.split('\n') if 'pi=' in l]
        mc = min([cost(A.astype(int), q) for q in perms] + [t])
        if mc >= t:
            os.makedirs(os.path.join(R, 'results', 'extremal'), exist_ok=True)
            open(os.path.join(R, 'results', 'extremal', f'G_{n}.txt'), 'w').write(txt)
            print(f'n={n}: CERTIFIED A(G) >= {t} after {k} solutions ({stats})', flush=True); p.kill(); return
        stats['near'] += 1
    p.kill(); print(f'n={n}: no certificate for {t}; {k} solutions examined ({stats})', flush=True)

if __name__ == '__main__':
    main()
