"""Summaries of results/laws_*.csv: group-free invariants versus symmetry."""
import csv, glob, os, collections, sys, math
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
fams = sys.argv[1:] or sorted((os.path.basename(p)[5:-4] for p in glob.glob(os.path.join(ROOT, 'results', 'laws_*.csv'))), key=lambda f: list(map(int, f.split('-'))))
for fam in fams:
    L = list(csv.DictReader(open(os.path.join(ROOT, 'results', f'laws_{fam}.csv'))))
    n = int(fam.split('-')[0]); asym = [r for r in L if r['aut'] == '1']; sym = [r for r in L if r['aut'] != '1']
    print(f"\n=== ({fam.replace('-', ',')}): {len(L)} graphs, {len(asym)} asymmetric")
    ok = sum(1 for r in L if r['wl4'] == r['orbits'])
    print(f"  4-vertex refinement recovers the orbit partition: {ok}/{len(L)}; asymmetric graphs fully separated: {sum(1 for r in asym if int(r['wl4']) == n)}/{len(asym)}")
    bad = [r for r in asym if int(r['wl4']) != n]
    if bad: print("    asymmetric graphs NOT separated (index: classes):", [(r['index'], r['wl4']) for r in bad][:12], '...' if len(bad) > 12 else '')
    fv = [r for r in L if r['e_lam'] == '1' and r['e_mu'] == '1']
    print(f"  graphs satisfying the 4-vertex condition: {len(fv)} with |Aut| = {sorted(int(r['aut']) for r in fv)}")
    half = [r for r in asym if r['e_lam'] == '1' or r['e_mu'] == '1']
    print(f"  asymmetric graphs with constant 4-vertex count on edges or on non-edges: {len(half)}")
    for p in [c for c in L[0] if c.startswith('prank')]:
        tab = collections.defaultdict(lambda: [0, 0, 0.0])
        for r in L:
            t = tab[int(r[p])]; t[0] += 1; t[1] += r['aut'] == '1'; t[2] += math.log(int(r['aut']))
        print(f"  {p}: rank -> graphs / asymmetric / geometric-mean |Aut|: " + '; '.join(f"{k}: {v[0]}/{v[1]}/{math.exp(v[2] / v[0]):.1f}" for k, v in sorted(tab.items())))
    ev = lambda rs: (min(int(r['even4']) for r in rs), sorted(int(r['even4']) for r in rs)[len(rs) // 2], max(int(r['even4']) for r in rs)) if rs else None
    print(f"  even 4-sets (min, median, max): asymmetric {ev(asym)}, symmetric {ev(sym)}")
