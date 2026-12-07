"""Build the corpus: dedupe raw/*.jsonl to one record per arXiv id (latest datestamp), keep new ids 2609-2612,
write corpus.jsonl + stats.txt + slice files of titles for skimming.
Usage: python3 build.py"""
import glob, json, collections, re

recs = {}
for fn in sorted(glob.glob('raw/*.jsonl')):
    for line in open(fn):
        r = json.loads(line)
        old = recs.get(r['id'])
        if old is None or r['datestamp'] > old['datestamp']:
            recs[r['id']] = r
new = [r for r in recs.values() if re.match(r'26(09|10|11|12)\.', r['id'])]
new.sort(key=lambda r: r['id'])
with open('corpus.jsonl', 'w') as f:
    for r in new:
        f.write(json.dumps(r, ensure_ascii=False) + '\n')

prim = collections.Counter(r['categories'].split()[0] for r in new)
arch = collections.Counter(r['categories'].split()[0].split('.')[0] for r in new)
anyc = collections.Counter(c for r in new for c in set(r['categories'].split()))
month = collections.Counter(r['id'][:4] for r in new)
with open('stats.txt', 'w') as f:
    f.write(f'all records harvested: {len(recs)}; new ids 2609-2612: {len(new)}\n')
    f.write(f'by month: {sorted(month.items())}\n\nby archive (primary): {arch.most_common()}\n\n')
    f.write('primary categories:\n' + '\n'.join(f'  {c:22s} {n}' for c, n in prim.most_common()) + '\n\n')
    f.write('any-listing categories (cross-lists counted):\n' + '\n'.join(f'  {c:22s} {n}' for c, n in anyc.most_common(120)))
print(open('stats.txt').read()[:1500])
