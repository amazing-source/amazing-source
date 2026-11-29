"""Markdown tables for LAWS.md from results/laws_*.csv."""
import csv, glob, os, collections, math
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
fams = sorted((os.path.basename(p)[5:-4] for p in glob.glob(os.path.join(ROOT, 'results', 'laws_*.csv'))), key=lambda f: list(map(int, f.split('-'))))
data = {f: list(csv.DictReader(open(os.path.join(ROOT, 'results', f'laws_{f}.csv')))) for f in fams}
print("### 4-vertex counts and symmetry\n")
print("| family | graphs | asymmetric | asymmetric graphs with all vertices separated | orbit partition recovered | graphs with the 4-vertex condition (their \\|Aut\\|) |")
print("|---|---|---|---|---|---|")
ta = ts = 0
for f, L in data.items():
    n = int(f.split('-')[0]); asym = [r for r in L if r['aut'] == '1']
    sep = sum(1 for r in asym if int(r['wl4']) == n); ta += len(asym); ts += sep
    fv = sorted(int(r['aut']) for r in L if r['e_lam'] == '1' and r['e_mu'] == '1')
    print(f"| ({f.replace('-', ',')}) | {len(L):,} | {len(asym):,} | {sep:,} | {sum(1 for r in L if r['wl4'] == r['orbits']):,} | {', '.join(f'{x:,}' for x in fv) if fv else 'none'} |")
print(f"\nAll {ts:,} of {ta:,} asymmetric graphs are separated.\n")
print("### The rank law\n")
print("Each cell: rank: graphs / asymmetric graphs / geometric mean of |Aut|.\n")
print("| family | p | from lowest to highest rank |")
print("|---|---|---|")
for f, L in data.items():
    for p in [c for c in L[0] if c.startswith('prank')]:
        tab = collections.defaultdict(lambda: [0, 0, 0.0])
        for r in L:
            t = tab[int(r[p])]; t[0] += 1; t[1] += r['aut'] == '1'; t[2] += math.log(int(r['aut']))
        if len(tab) < 2: continue
        def gm(v):
            x = math.exp(v[2] / v[0]); return f"{x:,.0f}" if x >= 100 else f"{x:.1f}"
        cells = '; '.join(f"**{k}**: {v[0]:,} / {v[1]:,} / {gm(v)}" for k, v in sorted(tab.items()))
        print(f"| ({f.replace('-', ',')}) | {p[6:]} | {cells} |")
