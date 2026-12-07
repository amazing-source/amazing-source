"""The corpus's own list of object types: what theorems, in every field, are about.

Reads OUT/results.jsonl (from fetch_fulltext.py) and pulls the head noun phrase out of every hypothesis of the forms
"Let X be a <type>", "Suppose X is a <type>", "For every <type>", "Every <type>", "There is no <type>",
"If X is a <type>".  Writes heads.tsv: count, number of papers, head, one example paper.
The list comes from the papers, not from a list of guesses; it is then marked by hand: which types can the
graph be (see forms.py).
Usage: python3 -I heads.py OUT [MIN_PAPERS]
"""
import collections
import json
import re
import sys

STOP = r'(?=[.,;:()]|\s(?:with|such|of|in|on|over|satisfying|whose|which|that|and|where|having|for|if|then|to|by|from|at|under|is|are|be|has|have|we|there)\b)'
NP = r'([a-z][a-z\-]*(?:\s[a-z][a-z\-]*){0,4}?)'
SYM = r'(?:\S{1,25}\s+)?'
PATS = [re.compile(p + NP + STOP) for p in (
    r'\b(?:Let|Suppose|Assume)\s+(?:that\s+)?' + SYM + r'(?:be|is|are)\s+(?:a|an|the|any|some)\s+',
    r'\b[Ff]or\s+(?:every|each|any|all)\s+',
    r'(?:^|\.\s)(?:Every|Each|Any)\s+',
    r'\b[Tt]here\s+(?:is|are|exists?)\s+no\s+',
    r'\bIf\s+' + SYM + r'is\s+(?:a|an)\s+',
)]
DROP = {'such', 'given', 'fixed', 'arbitrary', 'positive', 'real', 'nonnegative', 'non-negative', 'sufficiently',
        'large', 'small', 'integer', 'constant', 'number', 'element', 'point', 'function', 'map', 'set', 'subset',
        'pair', 'choice', 'value', 'solution', 'term', 'time', 'input', 'output', 'parameter', 'member', 'collection',
        'family', 'class', 'type', 'object', 'need', 'of them', 'instance', 'copy', 'label', 'entry', 'coefficient',
        'union', 'product', 'restriction', 'realization', 'factor', 'power', 'order', 'degree', 'weight', 'bound'}


def heads_of(s):
    for p in PATS:
        for m in p.finditer(s):
            h = norm(m.group(1))
            if h and not h.startswith(('sufficiently', 'positive integer', 'large ', 'distinct ')):
                yield h


def norm(h):
    w = h.split()
    while w and w[0] in ('a', 'an', 'the', 'any', 'some', 'every', 'each', 'given', 'fixed', 'arbitrary'):
        w = w[1:]
    if not w:
        return None
    last = w[-1]
    if len(last) > 4 and last.endswith('s') and not last.endswith(('ss', 'us', 'is', 'ous')):
        w[-1] = last[:-1]
    h = ' '.join(w)
    return None if h in DROP or len(h) < 4 else h


def main():
    OUT = sys.argv[1]
    MIN = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    cnt, papers, ex = collections.Counter(), collections.defaultdict(set), {}
    n = 0
    for line in open(OUT + '/results.jsonl'):
        try:
            r = json.loads(line)
        except ValueError:
            continue
        if 'error' in r:
            continue
        n += 1
        for s in r['thm'] + r['res']:
            for h in heads_of(s):
                cnt[h] += 1
                papers[h].add(r['id'])
                ex.setdefault(h, r['id'])
    rows = sorted((h for h in cnt if len(papers[h]) >= MIN), key=lambda h: -len(papers[h]))
    with open(OUT + '/heads.tsv', 'w') as f:
        f.write(f'# {n} papers; heads in at least {MIN} papers\n# statements\tpapers\thead\texample\n')
        for h in rows:
            f.write(f'{cnt[h]}\t{len(papers[h])}\t{h}\t{ex[h]}\n')
    print(f'{n} papers, {len(cnt)} distinct heads, {len(rows)} in >= {MIN} papers -> {OUT}/heads.tsv')


if __name__ == '__main__':
    main()
