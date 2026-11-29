"""Summarise results/census_*.csv as a markdown table (the asymmetry census)."""
import csv, glob, os, collections
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ASYM = {'25-12-5-6': 2, '26-10-3-4': 1, '29-14-6-7': 18, '35-18-9-9': 2240, '36-14-4-6': 28, '36-15-6-6': 25634,
        '37-18-8-9': 6726, '40-12-2-4': 1, '45-12-3-3': 8, '50-21-8-9': 2, '64-18-2-6': 1}
print("| family | asymmetric graphs | checked | swap-tight | with hidden near-symmetries | swap cost D | A(G) | Erdős–Rényi bound | attains it |")
print("|---|---|---|---|---|---|---|---|---|")
tot = chk = tight = 0
for fam, na in ASYM.items():
    p = os.path.join(ROOT, 'results', f'census_{fam}.csv')
    n, k, lam, mu = map(int, fam.split('-')); D = min(2 * (k - lam - 1), 2 * (k - mu)); er = (n - 1) // 2
    tot += na
    if not os.path.exists(p):
        print(f"| ({fam.replace('-', ',')}) | {na:,} | 0 | | | {D} | | {er} | |"); continue
    R = [r for r in csv.DictReader(open(p)) if r.get('A')]
    t = sum(1 for r in R if r['near_symmetries'] == '0'); chk += len(R); tight += t
    avals = collections.Counter(int(r['A']) for r in R)
    a = ', '.join(f"{v}" + (f" ({c:,})" if len(avals) > 1 else '') for v, c in sorted(avals.items()))
    att = 'yes' if set(avals) == {er} else ('no, parameters cap it at %d' % D if D < er else 'not all')
    print(f"| ({fam.replace('-', ',')}) | {na:,} | {len(R):,} | {t:,} | {len(R) - t:,} | {D} | {a} | {er} | {att} |")
print(f"\nChecked {chk:,} of {tot:,} asymmetric graphs; {tight:,} are swap-tight.")
