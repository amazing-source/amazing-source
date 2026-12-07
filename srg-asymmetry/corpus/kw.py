"""Abstract-level keyword pass over the whole corpus (titles AND abstracts), to catch papers whose titles hide relevance.
Each pattern is one technical notion native to srg(196,39,2,9) / PQ(3,12,9) or to a method family that could act on it.
Output: kw_hits.tsv (id, #distinct notions, notions, primary cat, title), sorted; kw_counts.txt (hits per notion).
Usage: python3 kw.py"""
import json, re, collections
P = {
 'srg': r'strongly regular', 'pq': r'partial quadrangle', 'gq': r'generali[sz]ed quadrangle', 'pg': r'partial geometr',
 'drg': r'distance[- ]regular', 'scheme': r'association scheme', 'krein': r'\bkrein\b', 'terw': r'terwilliger',
 'qsd': r'quasi[- ]symmetric', 'gdd': r'group divisible', 'sphdes': r'spherical (?:t-)?design', 'sphcode': r'spherical code',
 'twodist': r'two[- ]distance|few[- ]distance|s-distance', 'equiang': r'equiangular', 'seidel': r'seidel (?:matri|switch)',
 'frame': r'tight frame|grassmannian frame|equal[- ]norm', 'eucrep': r'euclidean representation|eigenspace embedding',
 'starcomp': r'star complement', 'orbmat': r'orbit matri|tactical decomposition|quotient matri|equitable partition',
 'twowt': r'two[- ]weight|two[- ]intersection|projective two', 'pds': r'partial difference set|difference set',
 'delsarte': r'delsarte|linear programming bound', 'cc': r'coherent configuration|coherent algebra', 'wl': r'weisfeiler',
 'hoff': r'hoffman|ratio bound|lov[aá]sz theta|theta function of a graph', 'interl': r'interlacing',
 'snf': r'smith normal form|\bp-rank|2-rank|3-rank|elementary divisor', 'lattice': r'integral lattice|even lattice|unimodular|gram matri',
 'theta': r'theta series|niemeier|leech|root lattice|kneser|mass formula|genus of (?:a )?lattice', 'disc': r'discriminant (?:group|form)',
 'sympl': r'symplectic (?:form|space|geometry|polar)|polar space|quadratic form over', 'pauli': r'pauli|stabili[sz]er code|subsystem code|gauge qubit',
 'addcode': r'additive code|gf\(4\)|\\mathbb\{f\}_4|quaternary', 'tern': r'ternary (?:code|self)|self-dual code|gleason|extremal (?:code|lattice)',
 'latin': r'latin square|orthogonal array|mols\b', 'hadam': r'hadamard matri|conference matri|weighing matri|butson',
 'switch': r'godsil[- ]mckay|switching|cospectral', 'design': r'block design|2-design|t-design|steiner (?:system|triple|quadruple)|bibd',
 'nonex': r'non-?existence|does not exist|do not exist|cannot exist', 'classif': r'classif(?:y|ication) of all|complete classification|isomorph rejection|exhaustive (?:computer )?search|computer search',
 'sat': r'\bsat solver|\bsat-based|drat|symmetry breaking', 'ilp': r'integer (?:linear )?program',
 'aut': r'automorphism group of (?:the|a|its)? ?(?:graph|design|code|geometry)|prime order automorphism|automorphisms of prime order',
 'cover': r'antipodal|distance-regular cover|covers? of (?:the )?complete graph', 'moore': r'moore graph|\bcage\b',
 'rank3': r'rank[- ](?:3|three) (?:graph|group|permutation)', 'sdp': r'semidefinite (?:program|relax|bound)|lasserre|sum-of-squares',
 'flag': r'flag algebra', 'cp': r'copositive|completely positive', 'clique': r'delsarte clique|maximal clique|clique geometr|clique partition',
 'lines': r'point-line|incidence structure|incidence geometr|configuration \d', 'diamond': r'diamond-free|every edge (?:lies )?in (?:exactly )?(?:one|a unique) triangle|locally .*?triangle',
 'spectrum': r'graph spectr|adjacency spectr|spectral characteri|determined by (?:its|their) spectr', 'gdesign': r'graphical design|design in a graph',
 'cayley': r'cayley graph', 'quantum_graph': r'graph state|quantum (?:latin|graph)', 'reg2': r'regular two-graph|two-graph',
 'mlsearch': r'(?:llm|language model|reinforcement learning|patternboost|funsearch|alphaevolve).*?(?:construct|extremal|combinator)',
}
R = {k: re.compile(v, re.I) for k, v in P.items()}
FIELDS = ('math', 'cs.IT', 'cs.DM', 'cs.DS', 'cs.CC', 'cs.LO', 'cs.AI', 'cs.LG', 'quant-ph', 'hep-th', 'math-ph', 'cs.SC', 'cs.CG')
hits, cnt = [], collections.Counter()
for l in open('corpus.jsonl'):
    r = json.loads(l)
    if not any(c.startswith(FIELDS) for c in r['categories'].split()):
        continue
    t = r['title'] + ' ' + r['abstract']
    m = [k for k, rx in R.items() if rx.search(t)]
    if m:
        cnt.update(m)
        hits.append((len(m), r['id'], ','.join(m), r['categories'].split()[0], r['title'].replace('\n', ' ')))
hits.sort(key=lambda h: (-h[0], h[1]))
with open('kw_hits.tsv', 'w') as f:
    for h in hits:
        f.write('\t'.join(map(str, h)) + '\n')
with open('kw_counts.txt', 'w') as f:
    for k, v in cnt.most_common():
        f.write(f'{k}\t{v}\n')
print(len(hits), 'papers with >=1 notion;', sum(1 for h in hits if h[0] >= 2), 'with >=2;', sum(1 for h in hits if h[0] >= 3), 'with >=3')
