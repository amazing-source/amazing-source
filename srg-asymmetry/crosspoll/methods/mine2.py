import json, re, collections
# outside math.CO / cs.DM; finite object settled (nonexistence / classification / exact bound) by computer + reduction or certificate
SETTLE = re.compile(r"does not exist|do not exist|non-?existence|there (?:is|are) no\b|we (?:prove|show) that no|cannot exist|classif(?:y|ied|ication)|enumerat(?:e|ed|ion) (?:all|every)|exact value|determin(?:e|ed) the exact|lower bound of \d+|upper bound of \d+|settl(?:e|es|ed)|resolv(?:e|es|ed)", re.I)
COMP = re.compile(r"SAT[- ]?(?:solver|solving|encoding|\+|modulo)|SAT\b|computer[- ]?(?:algebra|assisted|aided|search)|exhaustive(?:ly)? (?:search|enumerat|comput)|Gr[oö]bner|certif(?:y|ied|icate)|formally verified|\bLean\b|\bCoq\b|\bIsabelle\b|isomorph(?:ism)?[- ]free|orderly|canonical augmentation|symmetry[- ]breaking|cube[- ]and[- ]conquer|integer (?:linear )?program|MILP|branch[- ]and[- ]bound|interval arithmetic", re.I)
FIN = re.compile(r"finite|exhaustive|all (?:possible|candidate)|every (?:possible|candidate)|search space|case analysis|cases", re.I)
INSIDE = {'math.CO', 'cs.DM'}
hits = []
with open('corpus/corpus.jsonl') as f:
    for l in f:
        r = json.loads(l); cats = r.get('categories') or ''
        if isinstance(cats, str): cats = cats.split()
        if not cats or cats[0] in INSIDE: continue
        t = r.get('title', '') + '. ' + r.get('abstract', '')
        s = len(SETTLE.findall(t)); c = len(COMP.findall(t)); fi = len(FIN.findall(t))
        if s and c >= 2 and fi:
            hits.append((min(s, 3) + min(c, 5) + min(fi, 2), r['id'], cats[0], r.get('title', '')[:150]))
hits.sort(reverse=True)
json.dump(hits, open('methods/hits2.json', 'w'))
print(len(hits), collections.Counter(h[2] for h in hits).most_common(25))
for h in hits[:110]: print(h[0], h[1], h[2], '|', h[3])
