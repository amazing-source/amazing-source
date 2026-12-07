"""Pair every theorem statement with every form of the object; keep the pairs whose assumptions the object meets.

Inputs: OUT/results.jsonl (fetch_fulltext.py), marks.tsv (object types the graph can be: head <TAB> form <TAB> how),
the corpus (titles).  For each statement about a marked type:
  - reject it if it is garbled, asymptotic, or its assumptions name a property this form of the graph lacks
    (property tables below, exact, per form);
  - score it: what kind of result (nonexistence > bound/classification > other), how many quantities it involves
    that are UNKNOWN for the graph (automorphisms, colourings, partitions, p-ranks, ...: only these can give
    something new), and how many that are KNOWN exactly (these can only confirm, or contradict).
Writes OUT/pairs_all.tsv (one line per statement, best first) and OUT/pairs_<form>.tsv.
Usage: python3 -I pull.py OUT CORPUS [TOP_PER_FORM]
"""
import collections
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from heads import heads_of  # noqa: E402

R = lambda s: re.compile(s, re.I)
GRAPH_FAILS = (r'triangle-free|bipartite|planar|outerplanar|\btrees?\b|forests?|cubic|3-regular|claw-free'
               r'|C_?\{?4\}?-free|square-free|quadrilateral-free|chordal|interval graph|cograph|split graph'
               r'|threshold graph|complete multipartite|complete bipartite|line graph|series-parallel|edge-transitive'
               r'|arc-transitive|distance-transitive|symmetric graph|Cayley graph|circulant|vertex-transitive'
               r'|random graph|Erd[oő]s[-–]R[eé]nyi|tournament|digraph|directed graph|hypercube|grid graph'
               r'|of girth (?:at least )?[4-9]|odd girth (?:at least )?[5-9]|infinite graph|multigraph')
FAILS = {
    'graph': R(r'\b(' + GRAPH_FAILS + r')\b'),
    'linegraph': R(r'\b(' + GRAPH_FAILS + r')\b'),
    'incidence': R(r'\b(non-bipartite|triangles?|odd cycles?|[0-9]+-regular|regular graph|cubic|planar|\btrees?\b'
                   r'|forests?|vertex-transitive|Cayley|random|of girth (?:at least )?(?:9|1[0-9]))\b'),
}
HAS = {
    'graph': R(r'\b(strongly regular|distance-regular|partial quadrangle|partial geometr\w*|locally linear'
               r'|three (?:distinct )?eigenvalues|association scheme|coherent configuration|regular graph|k-regular'
               r'|d-regular|diameter (?:2|two)|K_?\{?4\}?-free|diamond-free|Ramanujan|walk-regular)\b'),
    'linegraph': R(r'\b(four (?:distinct )?eigenvalues|regular graph|Delsarte clique|least eigenvalue -?3)\b'),
    'incidence': R(r'\b(bipartite|biregular|semiregular|girth (?:8|eight)|C_?\{?4\}?-free|C_?\{?6\}?-free'
                   r'|Tanner graph|LDPC|Levi graph|incidence graph|generalized quadrangle)\b'),
    'pointset': R(r'\b(two-distance|2-distance|few distances|spherical (?:2-)?design|tight frame|Gram matrix)\b'),
    'lattice': R(r'\b(integral lattice|even lattice|theta series|root lattice)\b'),
}
KNOWN = {k: R(v) for k, v in {
    'graph': r'(number of vertices|number of edges|\bdegree|eigenvalue|spectral radius|spectral gap|second largest'
             r'|least eigenvalue|smallest eigenvalue|laplacian|algebraic connectivity|seidel|energy|triangles|girth'
             r'|diameter|spanning trees|wiener index|kirchhoff|estrada|closed walks|cycles of length|4-cycles'
             r'|codegree|common neighbo|lov[aá]sz|theta function)',
    'linegraph': r'(eigenvalue|\bdegree|cliques?|delsarte|spectral)',
    'incidence': r'(girth|eigenvalue|\bdegree|cycles|biregular|parity-check|minimum distance)',
    'matrix': r'(eigenvalue|\brank\b|\btrace\b|determinant|positive semidefinite|gram matri|0-1 matri|\{0,\s*1\}'
              r'|±1|\bentries\b|spectral)',
    'pointset': r'(cardinality|inner product|angles|distances|spherical (?:t-)?design|absolute bound|gegenbauer'
                r'|delsarte|linear programming bound|frame|gram)',
    'lattice': r'(\brank\b|determinant|discriminant|norm|even|integral)',
    'code': r'(length|dimension|dual code|singleton|griesmer|hamming bound|plotkin)',
    'abelian': r'(\border\b|sandpile|critical group|jacobian|discriminant)',
    'quantum': r'(qubit|graph state|stabilizer|clifford)',
    'walk': r'(mixing time|spectral gap|hitting time|cover time|return probabilit|stationary|relaxation time'
            r'|conductance)',
    'group': r'(\border\b|prime)',
    'matroid': r'(\brank\b|girth|characteristic polynomial)',
    'complex': r'(euler characteristic|f-vector|h-vector)',
    'polynomial': r'(characteristic polynomial|real-rooted|real roots)',
    'pq': r'(points|lines|incidences|linear hypergraph|uniform|collinear|partial linear space|partial geometr'
          r'|quadrangle|\(6,\s*3\)|ruzsa)',
    'metric': r'(two-distance|euclidean|hypermetric|negative type)',
    'algebra': r'(semisimple|commutative|bose-mesner|idempotent)',
    'design': r'(blocks?|replication|concurrence|efficiency|association|partially balanced)',
    'sft': r'(entropy|zeta function|periodic points|bowen-franks|flow equivalen|conjugac)',
    'tropical': r'(gonality|treewidth|rank of divisors|jacobian|chip-firing|riemann-roch)',
    'channel': r'(lov[aá]sz|theta|confusability|zero-error)',
}.items()}
UNKNOWN = {k: R(v) for k, v in {
    'graph': r'(automorphism|symmetr|independent sets?|independence number|chromatic|colou?ring|partition|equitable'
             r'|perfect code|induced subgraph|spread|ovoid|switching|cospectral|determined by (?:its )?spectrum'
             r'|hamiltonian (?:cycle|path)|perfect matching|1-factor|edge-colou?ring|subconstituent|local graph'
             r'|star complement|eigenvector|nodal domain|sign pattern|two-graph|triple intersection|terwilliger'
             r'|clique (?:partition|cover)|quotient|orbit|homomorphism|treewidth|domination|isomorphism)',
    'linegraph': r'(automorphism|colou?ring|independent|partition|spread|ovoid|isomorphism|induced subgraph)',
    'incidence': r'(minimum distance|stopping set|trapping set|codewords?|automorphism|cages?|isomorphism'
                 r'|colou?ring|perfect matching|embedding)',
    'matrix': r'(\brank\b over|p-rank|smith normal form|sign pattern|eigenvector|permutation similar|cospectral'
              r'|switching|integral similarity|rational canonical)',
    'pointset': r'(subsets?|rigid|uniqueness|unique|antipodal|equiangular|kissing|embedd|isometr|congruent|maximal)',
    'lattice': r'(kissing|minimum|roots?|automorphism|genus|class number|isometr|embed|theta series|modular form'
               r'|discriminant group|glue|overlattice|unimodular)',
    'code': r'(p-rank|minimum distance|weight enumerator|automorphism|self-orthogonal|self-dual|codewords of weight'
            r'|MDS|covering radius)',
    'abelian': r'(smith normal form|invariant factors|sylow|\brank\b|exponent|cyclic|structure|elementary abelian)',
    'quantum': r'(local complementation|local unitary|local clifford|entangle|schmidt|orbit|weight enumerator'
               r'|shadow|equivalence)',
    'walk': r'(cutoff|mixing time|hitting time|cover time)',
    'group': r'(fixed points|orbits|transitive|primitive|sylow|centralizer|normalizer|frobenius)',
    'matroid': r'(circuits|flats|hyperplanes|tutte polynomial|representable|minor)',
    'complex': r'(homology|betti|homotopy|cohen-macaulay|shellable|collapsible)',
    'polynomial': r'(matching polynomial|independence polynomial|chromatic polynomial|zeros|log-concave)',
    'pq': r'(spread|ovoid|subquadrangle|embedd|hyperoval|partition|resolution|parallel class|automorphism'
          r'|collineation|subgeometr|blocking set|transversal)',
    'metric': r'(embedding|distortion|isometr)',
    'algebra': r'(terwilliger|module|representation)',
    'design': r'(resolvab|automorphism|existence|nonexistence|optimal|derived design|residual design)',
    'sft': r'(conjugac|flow equivalen|shift equivalen|realiz)',
    'tropical': r'(gonality|treewidth|rank of divisors)',
    'channel': r'(shannon capacity|zero-error capacity|independence number|capacity|strong product)',
}.items()}
KIND = [(3, R(r'\b(there (?:is|are|exists?) no|do(?:es)? not exist|cannot|can not|impossible|non-?existence|never'
              r'|no such)\b')),
        (2, R(r'(\bat most\b|\bat least\b|≤|≥|\\leq|\\geq|\bupper bound|\blower bound)')),
        (2, R(r'\b(if and only if|iff|classif\w*|characteri[sz]\w*|unique\w*|isomorphic to)\b')),
        (1, R(r'\b(every|all|any|each)\b'))]
ASYMP = R(r'(sufficiently large|large enough|asymptotic|as n\s*(?:→|\\to|->)|almost (?:every|all)'
          r'|with high probability|w\.h\.p\.|\bo\(1\)|random (?:graph|matri|walk on a random))')


def quality(s):
    letters = sum(c.isalpha() for c in s) / max(1, len(s))
    words = s.split()
    return letters, sum(len(w) > 2 and w.isalpha() for w in words) / max(1, len(words))


def hypothesis(s):
    m = re.search(r'\b(Then|then|Moreover|we have)\b', s)
    return s[:m.start()] if m else s[:300]


def distinct(rx, s):
    return len({m.group(0).lower() for m in rx.finditer(s)}) if rx else 0


def main():
    OUT, CORPUS = sys.argv[1], sys.argv[2]
    TOP = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    here = os.path.dirname(os.path.abspath(__file__))
    marks = collections.defaultdict(list)
    for line in open(os.path.join(here, 'marks.tsv')):
        if line.strip() and not line.startswith('#'):
            head, form = line.rstrip('\n').split('\t')[:2]
            marks[head].append(form)
    title = {}
    for line in open(CORPUS):
        r = json.loads(line)
        title[r['id']] = (r['title'], (r.get('categories') or ' ').split()[0])
    pairs, stats = collections.defaultdict(list), collections.Counter()
    for line in open(os.path.join(OUT, 'results.jsonl')):
        try:
            r = json.loads(line)
        except ValueError:
            continue
        if 'error' in r:
            continue
        stats['papers'] += 1
        for s in r['thm'] + r['res']:
            hs = {h for h in heads_of(s) if h in marks}
            if not hs:
                continue
            stats['statements about a marked type'] += 1
            letters, real = quality(s)
            if letters < 0.55 or real < 0.35:
                stats['rejected: garbled'] += 1
                continue
            if ASYMP.search(s):
                stats['rejected: asymptotic'] += 1
                continue
            kind = sum(w for w, rx in KIND if rx.search(s)) - (len(s) > 1000)
            hyp = hypothesis(s)
            for form in {f for h in hs for f in marks[h]}:
                if form in FAILS and FAILS[form].search(hyp):
                    stats['rejected: assumption this form fails'] += 1
                    continue
                unk, kno = distinct(UNKNOWN.get(form), s), distinct(KNOWN.get(form), s)
                if unk == 0 and not (kno and kind >= 3):
                    stats['set aside: only known quantities, not a nonexistence claim'] += 1
                    continue
                sc = kind + 3 * min(unk, 3) + min(kno, 2) + 2 * distinct(HAS.get(form), s)
                pairs[form].append((sc, r['id'], form, ','.join(sorted(hs)), s))
    best = {}
    for form, L in pairs.items():
        L.sort(key=lambda x: -x[0])
        with open(os.path.join(OUT, f'pairs_{form}.tsv'), 'w') as f:
            for sc, aid, fm, h, s in L[:TOP]:
                f.write(f'{sc}\t{aid}\t{title.get(aid, ("", ""))[1]}\t{h}\t{" ".join(s.split())[:450]}\n')
        for x in L:
            key = (x[1], x[4][:200])
            if key not in best or x[0] > best[key][0]:
                best[key] = x
        stats[f'pairs: {form}'] = len(L)
    with open(os.path.join(OUT, 'pairs_all.tsv'), 'w') as f:
        for sc, aid, form, h, s in sorted(best.values(), key=lambda x: -x[0]):
            t, c = title.get(aid, ('', ''))
            f.write(f'{sc}\t{aid}\t{c}\t{form}\t{h}\t{t[:90]}\t{" ".join(s.split())[:700]}\n')
    stats['distinct statements kept'] = len(best)
    print('; '.join(f'{k}: {v}' for k, v in stats.items()))


if __name__ == '__main__':
    main()
