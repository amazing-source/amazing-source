"""
Markdown tables for Part II of LAWS.md (the four-vertex law, delimited), from

  results/levels/levels_FAMILY.csv + results/laws_FAMILY.csv    Spence catalogue
  results/rooted/rooted5_FAMILY.csv, rooted6_FAMILY.csv         vertex-rooted counts, levels 5 and 6
  results/latin/ls7.csv, ls8.csv[.gz]                           Latin squares of order 7 and 8
  results/sts19/random.csv, antipasch.csv                       Steiner triple systems of order 19
  results/level5_unresolved.csv, results/fourvc63.csv           graphs that need level 5
"""
import csv, gzip, os, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg
R = tg.RES
FAMS = '25-12-5-6 26-10-3-4 28-12-6-4 29-14-6-7 35-18-9-9 36-14-4-6 36-15-6-6 37-18-8-9 40-12-2-4 45-12-3-3 50-21-8-9 64-18-2-6'.split()


def rd(path):
    if not os.path.exists(path) and os.path.exists(path + '.gz'): path += '.gz'
    return csv.DictReader(gzip.open(path, 'rt') if path.endswith('.gz') else open(path))


def tally(rows, n, c):
    for r in rows:
        a = int(r['aut']); o = int(r['orbits']); full = int(r['cl_full'])
        if a == 1:
            c['asym'] += 1
            c['kconst'] += r['kap_vals'] == '1'; c['a1'] += r['a_vals'] == '1'; c['b1'] += r['b_vals'] == '1'
            c['p4'] += full == n; c['edge'] += int(r['cl_edge']) == n; c['non'] += int(r['cl_non']) == n
            c['kref'] += int(r['cl_kappa_ref']) == n
        else:
            c['sym'] += 1; c['sym_p4'] += full == o
            c['sym_kconst'] += r['kap_vals'] == '1'; c['sym_4vc'] += (r['a_vals'] == '1' and r['b_vals'] == '1')
    return c


def catalogue():
    c = collections.Counter(); v = collections.Counter()
    for f in FAMS:
        n = int(f.split('-')[0])
        laws = {int(r['index']): r for r in rd(os.path.join(R, f'laws_{f}.csv'))}
        rows = []
        for r in rd(os.path.join(R, 'levels', f'levels_{f}.csv')):
            r['aut'] = laws[int(r['idx'])]['aut']; r['orbits'] = laws[int(r['idx'])]['orbits']; rows.append(r)
        tally(rows, n, c)
        r5 = {int(r['idx']): int(r['classes']) for r in rd(os.path.join(R, 'rooted', f'rooted5_{f}.csv'))}
        p6 = os.path.join(R, 'rooted', f'rooted6_{f}.csv')
        r6 = {int(r['index']): int(r['classes']) for r in rd(p6)} if os.path.exists(p6) or os.path.exists(p6 + '.gz') else {}
        for i, cl in r5.items():
            if laws[i]['aut'] != '1': continue
            v['asym'] += 1; v['v5'] += cl == n; v['v6'] += (cl == n or r6.get(i, 0) == n)
    return c, v


def main():
    cat, v = catalogue()
    src = [('Spence catalogue, 12 parameter sets, 25 to 64 vertices', cat)]
    src.append(('Latin squares of order 7, (49,18,7,6)', tally(rd(os.path.join(R, 'latin', 'ls7.csv')), 49, collections.Counter())))
    src.append(('Latin squares of order 8, (64,21,8,6), all 283,657 main classes', tally(rd(os.path.join(R, 'latin', 'ls8.csv')), 64, collections.Counter())))
    src.append(('random Steiner triple systems of order 19, (57,24,11,9)', tally(rd(os.path.join(R, 'sts19', 'random.csv')), 57, collections.Counter())))
    ap = list(rd(os.path.join(R, 'sts19', 'antipasch.csv')))
    src.append(('anti-Pasch Steiner triple systems of order 19', tally(ap, 57, collections.Counter())))
    print('### Asymmetric graphs\n')
    print('| source | asymmetric graphs | K4 count per vertex constant | edge values of ε constant | non-edge values constant | all vertices separated at level 4 (pairs) | from edge values only | from non-edge values only | from K4 counts and the graph |')
    print('|---|---|---|---|---|---|---|---|---|')
    tot = collections.Counter()
    for name, c in src:
        tot.update(c)
        print(f"| {name} | {c['asym']:,} | {c['kconst']:,} | {c['a1']:,} | {c['b1']:,} | {c['p4']:,} | {c['edge']:,} | {c['non']:,} | {c['kref']:,} |")
    print(f"| total | {tot['asym']:,} | {tot['kconst']:,} | {tot['a1']:,} | {tot['b1']:,} | {tot['p4']:,} | {tot['edge']:,} | {tot['non']:,} | {tot['kref']:,} |")
    print('\n### Vertex-rooted counts\n')
    print('| source | asymmetric | V_5 separates all vertices | V_5 or V_6 | not separated at level 6 |')
    print('|---|---|---|---|---|')
    print(f"| Spence catalogue | {v['asym']:,} | {v['v5']:,} | {v['v6']:,} | {v['asym'] - v['v6']:,} |")
    a5 = [int(r['v5_classes']) for r in ap if r['aut'] == '1']
    a6 = [int(r['v6_classes']) for r in ap if r['aut'] == '1' and r.get('v6_classes')]
    print(f"| anti-Pasch STS(19) | {len(a5):,} | {sum(x == 57 for x in a5)} ({min(a5)} to {max(a5)} classes) | "
          f"{sum(x == 57 for x in a6)} of {len(a6)} tested | {sum(x < 57 for x in a6)} of {len(a6)} |")
    print('\n### Symmetric graphs\n')
    print('| source | symmetric graphs | orbit partition recovered at level 4 | at level 5 | K4 count per vertex constant | 4-vertex condition |')
    print('|---|---|---|---|---|---|')
    un = collections.Counter(); ok5 = collections.Counter()
    for r in rd(os.path.join(R, 'level5_unresolved.csv')):
        s = 'latin-8' if r['source'] == 'latin-8' else 'cat'
        un[s] += 1; ok5[s] += r['orbits'] == r['level5_classes']
    names = ['cat', None, 'latin-8', None, None]
    for (name, c), s in zip(src, names):
        if not c['sym']: continue
        rec5 = c['sym_p4'] + (ok5[s] if s else 0)
        print(f"| {name.split(',')[0]} | {c['sym']:,} | {c['sym_p4']:,} | {rec5:,} | {c['sym_kconst']:,} | {c['sym_4vc']:,} |")
    f63 = list(rd(os.path.join(R, 'fourvc63.csv')))
    print(f"| 4-vertex-condition graphs on 63 vertices | {len(f63)} | {sum(r['orbits'] == '1' for r in f63)} | "
          f"{sum(r['orbits'] == r['level5_classes'] for r in f63)} | {len(f63)} | {len(f63)} |")
    need5 = un['cat'] + un['latin-8'] + sum(r['orbits'] != '1' for r in f63)
    total = sum(c['asym'] + c['sym'] for _, c in src) + len(f63)
    print(f"\n{total:,} graphs in all; {need5} need level 5, none of them asymmetric.")


if __name__ == '__main__':
    main()
