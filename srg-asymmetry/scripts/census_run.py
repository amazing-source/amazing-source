"""
Asymmetry census driver.

For every asymmetric graph G of a family with parameters (n,k,lambda,mu):

  D = min(2(k-lambda-1), 2(k-mu))   cost of the cheapest "swap two vertices" symmetrization,
                                     so A(G) <= D always
  T = 2D - 2                        any permutation that could beat the swap has mism <= T

scripts/census lists every permutation pi != id with mism(pi) <= T.  For each one the exact
symmetrization cost c(pi) (sum over orbits of pi on pairs of min(#edges, #non-edges)) is
computed here, and

  A(G) = min(D, min c(pi))          Erdos-Renyi degree of asymmetry, exact
  B(G) = min(2D, min mism(pi))      Spencer's asymmetry, exact

A graph with no such permutation is "swap-tight": nothing is cheaper than swapping two vertices.

usage: census_run.py FAMILY [WORKERS] [SELECT]
  SELECT: all (default) | first:N | sample:N:SEED | list:i,j,k   (1-based indices in the g6 file)
Appends to results/census_FAMILY.csv (resumable) and results/census_near_FAMILY.txt.
"""
import sys, os, csv, subprocess, time, random, multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg

ROOT = tg.ROOT
# engine: scripts/census (reference) or scripts/census2 (optimised); CENSUS_FAMILY is passed to census2
BIN = os.path.join(ROOT, 'scripts', os.environ.get('CENSUS_BIN', 'census'))
EXTRA = [os.environ['CENSUS_FAMILY']] if os.environ.get('CENSUS_FAMILY') else []


def cost_and_type(A, perm):
    n = len(A)
    seen = np.zeros((n, n), dtype=bool)
    tot = 0
    for i in range(n):
        for j in range(i + 1, n):
            if seen[i, j]:
                continue
            e = 0; L = 0; a, b = i, j
            while not seen[min(a, b), max(a, b)]:
                seen[min(a, b), max(a, b)] = True
                e += int(A[a, b]); L += 1
                a, b = perm[a], perm[b]
            tot += min(e, L - e)
    cyc = []; done = [False] * n
    for i in range(n):
        if done[i]:
            continue
        L = 0; j = i
        while not done[j]:
            done[j] = True; j = perm[j]; L += 1
        cyc.append(L)
    return tot, sorted(cyc, reverse=True)


def work(args):
    fam, idx, A, T, D = args
    n = len(A)
    txt = f"{n}\n" + "\n".join(''.join(map(str, r)) for r in A) + "\n"
    t0 = time.time()
    env = dict(os.environ, OMP_NUM_THREADS='1')
    out = subprocess.run([BIN, str(T)] + EXTRA, input=txt.encode(), capture_output=True, env=env).stdout.decode()
    dt = time.time() - t0
    res = [l for l in out.split('\n') if l.startswith('RESULT')]
    if not res:
        return fam, idx, None, None, dt
    stats = dict(kv.split('=') for kv in res[0].split()[1:])
    sols = sorted(set(l for l in out.split('\n') if l.startswith('SOL')))
    near = []
    autos = 0
    for l in sols:
        mism = int(l.split('mism=')[1].split()[0])
        if mism == 0:                      # automorphisms of a symmetric graph are not near-symmetries
            autos += 1; continue
        perm = list(map(int, l.split('pi=')[1].split(',')))
        c, cyc = cost_and_type(A, perm)
        near.append((mism, c, cyc, perm))
    stats['automorphisms_found'] = autos
    return fam, idx, stats, near, dt


def main():
    fam = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    select = sys.argv[3] if len(sys.argv) > 3 else 'all'
    n, k, lam, mu = map(int, fam.split('-'))
    D = min(2 * (k - lam - 1), 2 * (k - mu)); T = 2 * D - 2
    mats = tg.read_g6(os.path.join(tg.G6, fam + '.g6'))
    grp = tg.dreadnaut_groups(mats)
    asym = [i + 1 for i, g in enumerate(grp) if g[0] == 1]
    tag = ''
    if os.environ.get('CENSUS_SYM'):       # run the symmetric graphs with 1 < |Aut| <= CENSUS_SYM instead
        cap = int(os.environ['CENSUS_SYM']); tag = 'sym_'
        asym = [i + 1 for i, g in enumerate(grp) if 1 < g[0] <= cap]
    # self-complementary parameter sets: complements have the same near-symmetries, do one per pair
    partner = {}
    if n == 2 * k + 1:
        canon = tg.labelg([tg.to_g6(A) for A in mats])
        ccanon = tg.labelg([tg.to_g6(tg.comp(A)) for A in mats])
        pos = {c: i + 1 for i, c in enumerate(canon)}
        for i in asym:
            j = pos.get(ccanon[i - 1])
            if j is not None and j < i:
                partner[i] = j
    todo = [i for i in asym if i not in partner]
    if select.startswith('first:'):
        todo = todo[:int(select.split(':')[1])]
    elif select.startswith('sample:'):
        _, N, seed = select.split(':'); random.Random(int(seed)).shuffle(todo); todo = sorted(todo[:int(N)])
    elif select.startswith('list:'):
        want = set(map(int, select.split(':')[1].split(','))); todo = [i for i in todo if i in want]
    os.makedirs(tg.RES, exist_ok=True)
    path = os.path.join(tg.RES, f'census_{tag}{fam}.csv')
    npath = os.path.join(tg.RES, f'census_near_{tag}{fam}.txt')
    done = set()
    if os.path.exists(path):
        raw = open(path).read()
        if raw and not raw.endswith('\n'):            # a killed run may leave a partial last line
            raw = raw[:raw.rfind('\n') + 1]; open(path, 'w').write(raw)
        for r in csv.DictReader(open(path)):
            try:
                if r['seconds'] is not None: done.add(int(r['index']))
            except (ValueError, TypeError):
                pass
    new = not os.path.exists(path)
    f = open(path, 'a', newline=''); w = csv.writer(f)
    if new:
        w.writerow(['family', 'index', 'n', 'D', 'T', 'near_symmetries', 'min_mism', 'min_cost', 'A', 'B',
                    'roots', 'root_pass', 'nodes', 'seconds'])
    nf = open(npath, 'a')
    jobs = [(fam, i, mats[i - 1], T, D) for i in todo if i not in done]
    print(f"{fam}: n={n} D={D} T={T}; asymmetric {len(asym)}, representatives {len(asym) - len(partner)}, "
          f"selected {len(todo)}, already done {len(todo) - len(jobs)}, to run {len(jobs)}", flush=True)
    t0 = time.time(); cnt = 0; tight = 0
    with mp.Pool(workers) as pool:
        for fam_, idx, stats, near, dt in pool.imap_unordered(work, jobs, chunksize=1):
            cnt += 1
            if stats is None:
                print(f"  #{idx}: FAILED", flush=True); continue
            if near:
                mm = min(x[0] for x in near); mc = min(x[1] for x in near)
                for mism, c, cyc, perm in near:
                    nf.write(f"{idx} mism={mism} cost={c} cycles={'.'.join(map(str, cyc))} pi={','.join(map(str, perm))}\n")
                nf.flush()
            else:
                mm = ''; mc = ''; tight += 1
            Aval = min(D, mc) if near else D
            Bval = min(2 * D, mm) if near else 2 * D
            if tag and stats['automorphisms_found'] != grp[idx - 1][0] - 1:
                print(f"  #{idx}: WARNING automorphisms found {stats['automorphisms_found']} != |Aut|-1 = {grp[idx - 1][0] - 1}", flush=True)
            w.writerow([fam, idx, n, D, T, len(near), mm, mc, Aval, Bval, stats['roots'], stats['root_pass'], stats['nodes'], f"{dt:.2f}"])
            f.flush()
            if cnt % 50 == 0 or cnt == len(jobs):
                el = time.time() - t0
                print(f"  {cnt}/{len(jobs)} done, {el:.0f}s elapsed, {el / cnt:.2f}s per graph, swap-tight so far {tight}", flush=True)
    # write complement partners as copies
    if partner:
        rows = {int(r['index']): r for r in csv.DictReader(open(path))}
        for i, j in sorted(partner.items()):
            if j in rows and i not in rows:
                r = dict(rows[j]); r['index'] = i; r['seconds'] = f"complement of #{j}"
                w.writerow([r[c] for c in ['family', 'index', 'n', 'D', 'T', 'near_symmetries', 'min_mism', 'min_cost', 'A', 'B', 'roots', 'root_pass', 'nodes', 'seconds']])
        f.flush()
    f.close(); nf.close()
    print('done', flush=True)


if __name__ == '__main__':
    main()
