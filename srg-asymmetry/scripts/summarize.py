"""Print the summary tables (markdown) from results/*.csv."""
import csv, collections, statistics, os, gzip, io
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def R(f):
    p = os.path.join(ROOT, 'results', f)
    fh = open(p) if os.path.exists(p) else io.TextIOWrapper(gzip.open(p + '.gz'))
    return list(csv.DictReader(fh))
P, T, L = R('twograph_parents.csv'), R('twographs.csv'), R('local_types.csv')

print("## Census (all families with more than one graph)\n")
print("| family | graphs | asymmetric | % |\n|---|---|---|---|")
c = collections.OrderedDict()
for r in L:
    c.setdefault(r['family'], [0, 0]); c[r['family']][0] += 1; c[r['family']][1] += r['aut'] == '1'
for f, (t, a) in c.items():
    print(f"| ({f.replace('-', ',')}) | {t} | {a} | {100*a/t:.1f} |")

print("\n## Two-graph worlds\n")
print("| points N | two-graphs | with trivial group | largest group |\n|---|---|---|---|")
byN = collections.defaultdict(list)
for t in T: byN[int(t['N'])].append(int(t['aut_twograph']))
for N, v in sorted(byN.items()):
    print(f"| {N} | {len(v)} | {sum(1 for x in v if x == 1)} | {max(v)} |")

print("\n## Asymmetric SRGs split by parent two-graph\n")
print("| family | role | graphs | asymmetric | parent symmetric | parent asymmetric |\n|---|---|---|---|---|---|")
fam = collections.OrderedDict()
for r in P:
    f = fam.setdefault((r['family'], r['role']), [0, 0, 0, 0]); f[0] += 1
    if r['aut_srg'] == '1':
        f[1] += 1; f[2 if r['aut_twograph'] != '1' else 3] += 1
for (k, role), v in fam.items():
    if v[0] > 1: print(f"| ({k.replace('-', ',')}) | {role} | {v[0]} | {v[1]} | {v[2]} | {v[3]} |")

print("\n## Local types in asymmetric graphs (G1 = neighbourhood graph, G2 = non-neighbourhood graph)\n")
print("| family | asymmetric graphs | median # G1 types / n | G1 separates all vertices | (G1,G2) separates all vertices |\n|---|---|---|---|---|")
for f in c:
    n = int(f.split('-')[0]); A = [r for r in L if r['family'] == f and r['aut'] == '1']
    if not A: continue
    g1 = sum(1 for r in A if int(r['types_G1']) == n); pr = sum(1 for r in A if int(r['types_pair']) == n)
    med = statistics.median(int(r['types_G1']) for r in A)
    print(f"| ({f.replace('-', ',')}) | {len(A)} | {med:g} / {n} | {g1} ({100*g1/len(A):.0f}%) | {pr} ({100*pr/len(A):.0f}%) |")
