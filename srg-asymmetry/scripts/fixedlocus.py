"""
Size of the symmetric locus.  For a complete family, N = n! * sum_G 1/|Aut G| labelled graphs.
For a permutation sigma of prime order q with c q-cycles and f fixed points,
    F(sigma) = #{labelled graphs fixed by sigma} = sum_G a_G(q,c) / |Aut G| * q^c c! f!
where a_G(q,c) = number of elements of Aut G of that cycle type.  Reported in bits (log2) next to
o(sigma) = number of orbits of sigma on vertex pairs (the bits a sigma-invariant arbitrary graph has).
usage: fixedlocus.py FAMILY [CAP]  -> results/fixedlocus_FAMILY.csv
"""
import sys, os, csv, math, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg, autgroup as ag

def cycle_type(p):
    n = len(p); seen = [False] * n; t = []
    for i in range(n):
        if seen[i]: continue
        L = 0; j = i
        while not seen[j]: seen[j] = True; j = p[j]; L += 1
        t.append(L)
    return tuple(sorted(t, reverse=True))

def main():
    fam = sys.argv[1]; cap = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
    n = int(fam.split('-')[0])
    mats = tg.read_g6(os.path.join(tg.G6, fam + '.g6'))
    laws = {int(x['index']): x for x in csv.DictReader(open(os.path.join(tg.RES, f'laws_{fam}.csv')))}
    mass = 0.0; contrib = collections.Counter(); incomplete = 0
    for gi, A in enumerate(mats, 1):
        aut = int(laws[gi]['aut']); mass += 1 / aut
        if aut == 1: continue
        els, full = ag.elements(ag.generators(A), n, cap)
        if not full: incomplete += 1; continue
        for g in els:
            t = cycle_type(g)
            q = t[0]
            if q == 1: continue
            if all(x in (1, q) for x in t) and all(q % d for d in range(2, int(q ** .5) + 1)):
                c = t.count(q); contrib[(q, c)] += 1 / aut
    lN = math.lgamma(n + 1) / math.log(2) + math.log2(mass)
    pairs = n * (n - 1) // 2
    out = open(os.path.join(tg.RES, f'fixedlocus_{fam}.csv'), 'w', newline=''); w = csv.writer(out)
    w.writerow(['family', 'q', 'cycles', 'fixed', 'log2_N', 'log2_F', 'orbits_on_pairs', 'ratio_F', 'ratio_orbits', 'groups_skipped'])
    for (q, c), v in sorted(contrib.items()):
        f = n - q * c
        lF = math.log2(v) + c * math.log2(q) + (math.lgamma(c + 1) + math.lgamma(f + 1)) / math.log(2)
        o = f * (f - 1) // 2 + f * c + q * c * (c - 1) // 2 + c * (q - 1) // 2
        w.writerow([fam, q, c, f, f'{lN:.2f}', f'{lF:.2f}', o, f'{lF / lN:.4f}', f'{o / pairs:.4f}', incomplete])
    out.close()
    print(fam, f'log2 N = {lN:.1f} bits, C(n,2) = {pairs}, groups not enumerated {incomplete}')

if __name__ == '__main__':
    main()
