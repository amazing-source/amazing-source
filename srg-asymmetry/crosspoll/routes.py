"""The routes: every result in the corpus that proves a finite object does not exist, in any field, with its technique.

A route = (what was ruled out, by which technique).  Its requirements are the technique's inputs; the question
for each route is whether the technique transfers to the object.  Reads OUT/results.jsonl and the corpus
(title, abstract, category), writes OUT/routes.tsv: technique tags, category, paper, statement.
Usage: python3 -I routes.py OUT CORPUS
"""
import collections
import json
import re
import sys

NONEX = re.compile(r'(there (?:is|are|exists?) no\b|do(?:es)? not exist|non-?existence of|cannot exist|can not exist'
                   r'|is not realizable|are not realizable)', re.I)
PARAMS = re.compile(r'(\(\s*\d+\s*,\s*\d+|of order \d+|with parameters|\b[nvkdq]\s*=\s*\d+|\bon \d+ (?:vertices|points)'
                    r'|of length \d+|\d+ qubits|of size \d+|\[\s*\d+\s*,\s*\d+)')
FINITE = re.compile(r'\b(graphs?|designs?|codes?|matri(?:x|ces)|geometr\w+|quadrangles?|planes?|configurations?'
                    r'|lattices?|packings?|tilings?|polytopes?|schemes?|arrays?|squares?|sequences?|frames?|states?'
                    r'|channels?|networks?|hypergraphs?|systems?|difference sets?|spreads?|ovoids?|caps?|arcs?'
                    r'|covers?|t-designs?|polygons?|maps?|embeddings?|colou?rings?|partitions?)\b', re.I)
ALGO = re.compile(r'(algorithm|polynomial[- ]time|NP-(?:hard|complete)|\bETH\b|SETH|W\[1\]|\bFPT\b|mechanism'
                  r'|protocol|approximation (?:ratio|scheme)|oracle|running time|hardness|query complexity'
                  r'|communication complexity|streaming|SoS proof|kerneli[sz]ation|equilibri)', re.I)
TECH = {
    'SAT/ILP/search': r'(\bSAT\b|\bILP\b|\bMILP\b|integer (?:linear )?programm|exhaustive (?:computer )?search|computer search'
                      r'|backtrack|isomorph(?:ism)? rejection|canonical augmentation|\bDRAT\b|clique search|SAT solver)',
    'LP/SDP': r'\b(linear programming|semidefinite|SDP|Delsarte|Lov[aá]sz|sum of squares|moment|flag algebra)',
    'spectral': r'\b(eigenvalue|interlacing|spectr\w+|star complement|Seidel|Laplacian)',
    'lattice/modular': r'\b(lattice|theta|modular form|genus|discriminant|quadratic form|Hasse|Minkowski)',
    'arithmetic': r'\b(Bruck[–-]Ryser|Hilbert symbol|Smith normal form|p-rank|congruence|quadratic residue'
                  r'|field descent|Gauss sum|cyclotomic|character sum)',
    'groups/characters': r'\b(automorphism|character theory|orbit matri|permutation group|fixed points|Sylow'
                         r'|representation)',
    'codes/weights': r'\b(weight enumerator|MacWilliams|shadow|Gleason|self-dual|minimum distance|Pless)',
    'quantum': r'\b(qubit|quantum code|stabilizer|entangle|Bell|nonlocal|AME|SIC|unitary design)',
    'topology/geometry': r'\b(homology|Euler characteristic|Borsuk|topolog|Lefschetz|fixed[- ]point theorem)',
    'counting/design': r'\b(double counting|counting argument|intersection numbers|triple intersection|Krein'
                       r'|absolute bound|Fisher)',
    'algebraic/polynomial': r'\b(Gr[oö]bner|polynomial method|Nullstellensatz|resultant|ideal)',
}
TECH = {k: re.compile(v, 0 if k == 'SAT/ILP/search' else re.I) for k, v in TECH.items()}


def main():
    OUT, CORPUS = sys.argv[1], sys.argv[2]
    meta = {}
    for line in open(CORPUS):
        r = json.loads(line)
        meta[r['id']] = (r['title'], (r.get('categories') or ' ').split()[0], r.get('abstract') or '')
    rows, cats, techs = [], collections.Counter(), collections.Counter()
    for line in open(OUT + '/results.jsonl'):
        try:
            r = json.loads(line)
        except ValueError:
            continue
        if 'error' in r:
            continue
        title, cat, abstract = meta.get(r['id'], ('', '', ''))
        hits = []
        for s in r['thm'] + r['res']:
            m = NONEX.search(s)
            if m and FINITE.search(s[max(0, m.start() - 60):m.end() + 100]) and PARAMS.search(s) \
                    and not ALGO.search(s):
                hits.append(s)
        if not hits:
            continue
        context = ' '.join([title, abstract] + r['thm'] + r['res'])
        tags = [k for k, rx in TECH.items() if rx.search(context)]
        best = min(hits, key=len) if len(hits) > 1 else hits[0]
        rows.append((cat, r['id'], ','.join(tags) or '-', title, ' '.join(best.split())[:500]))
        cats[cat.split('.')[0]] += 1
        for t in tags:
            techs[t] += 1
    rows.sort()
    with open(OUT + '/routes.tsv', 'w') as f:
        for cat, aid, tags, title, s in rows:
            f.write(f'{aid}\t{cat}\t{tags}\t{title[:90]}\t{s}\n')
    print(f'{len(rows)} papers with a nonexistence result about a finite object')
    print('by field:', dict(cats.most_common()))
    print('by technique:', dict(techs.most_common()))


if __name__ == '__main__':
    main()
