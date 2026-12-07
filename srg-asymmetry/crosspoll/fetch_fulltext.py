"""Full texts of the corpus, reduced to what a route card needs.

For every paper of 2609-2611 in CORPUS (JSON lines with 'id', 'title', 'abstract'), download the latest PDF from
arXiv's public bulk copy (bucket arxiv-dataset on storage.googleapis.com), convert it with pdftotext, delete the
PDF, and append one JSON line to OUT/results.jsonl:
  thm  theorem-type blocks (Theorem, Proposition, Corollary, Lemma, Conjecture, ...), up to 1500 characters each
  res  sentences that state a result (we prove/show, there is no, does not exist, at most, classify, ...)
  fp   passages matching number fingerprints of srg(99,14,1,2) and srg(196,39,2,9)
Papers are taken in order of how result-like their abstract is; every paper is fetched in the end.
Resumable.  December papers are not in the bucket yet.
Usage: python3 -I fetch_fulltext.py CORPUS OUT [LIMIT]
"""
import json
import os
import re
import subprocess
import sys
import threading
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

CORPUS, OUT = sys.argv[1], sys.argv[2]
LIMIT = int(sys.argv[3]) if len(sys.argv) > 3 else None
TMP = os.path.join(OUT, 'tmp')
os.makedirs(TMP, exist_ok=True)
UA = {'User-Agent': 'metadata-harvest (research use)'}
API = 'https://storage.googleapis.com/storage/v1/b/arxiv-dataset/o'
GET = 'https://storage.googleapis.com/arxiv-dataset/'

RES = re.compile(r"\b(we (?:prove|show|establish|determine|classify|obtain|derive|construct)|there (?:is|are|exists?) no"
                 r"|do(?:es)? not exist|cannot|can not|non-?existence|impossib|no such|at most|at least|upper bound"
                 r"|lower bound|classif|uniquely|unique|if and only if|characteri[sz]|obstruct|necessary condition"
                 r"|necessary and sufficient|sharp|tight|rigid)", re.I)
HDR = re.compile(r'(?m)^[ \t]*(Theorem|Proposition|Corollary|Lemma|Conjecture|Claim|Problem|Question|Fact)\b[ \t]*'
                 r'([0-9]+(?:\.[0-9]+)*[a-z]?|[A-Z])?[ \t]*(\([^)\n]{0,80}\))?[ \t]*[.:]')
S = r'[\s,;&$(){}\[\]]{1,8}'
FP = {
    'srg99': re.compile(r'\b99' + S + r'14' + S + r'1' + S + r'2\b'),
    'srg196': re.compile(r'\b196' + S + r'39' + S + r'2' + S + r'9\b'),
    'pq262': re.compile(r'\(\s*2\s*,\s*6\s*,\s*2\s*\)'),
    'pq3129': re.compile(r'\(\s*3\s*,\s*12\s*,\s*9\s*\)'),
    'cos99': re.compile(r'1\s*/\s*28.{0,300}2\s*/\s*7|2\s*/\s*7.{0,300}1\s*/\s*28'),
    'cos196': re.compile(r'3\s*/\s*52.{0,300}10\s*/\s*39|10\s*/\s*39.{0,300}3\s*/\s*52'),
    'seq': re.compile(r'\b(6273|494019)\b'),
    'v99': re.compile(r"99-graph|Conway'?s?\s+99|99 vertices|order 99\b", re.I),
    'v196': re.compile(r'196 vertices|srg\s*\(\s*196|order 196\b', re.I),
    'cover49': re.compile(r'K_?\{?49\}?.{0,80}\b13\b|\b13\b.{0,80}K_?\{?49\}?'),
}
PRE = {'srg99': '99', 'srg196': '196', 'pq262': '6', 'pq3129': '12', 'cos99': '28', 'cos196': '52', 'seq': '6273',
       'v99': '99', 'v196': '196', 'cover49': '49'}


def http(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=180) as r:
                return r.read()
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(2 ** i)


def bucket_index():
    path = os.path.join(OUT, 'gcs_index.json')
    if os.path.exists(path):
        return json.load(open(path))
    idx = {}
    for month in ('2609', '2610', '2611'):
        token = None
        while True:
            q = {'prefix': f'arxiv/arxiv/pdf/{month}/', 'maxResults': 1000, 'fields': 'nextPageToken,items(name,size)'}
            if token:
                q['pageToken'] = token
            d = json.loads(http(API + '?' + urllib.parse.urlencode(q)))
            for it in d.get('items', []):
                base = it['name'].rsplit('/', 1)[1][:-4]
                if 'v' not in base:
                    continue
                aid, v = base.split('v')
                if aid not in idx or int(v) > idx[aid][1]:
                    idx[aid] = (it['name'], int(v), int(it['size']))
            token = d.get('nextPageToken')
            if not token:
                break
    json.dump(idx, open(path, 'w'))
    return idx


def extract(text):
    text = re.sub(r'-\n(?=[a-z])', '', text)
    thm = []
    heads = list(HDR.finditer(text))
    for i, m in enumerate(heads):
        end = heads[i + 1].start() if i + 1 < len(heads) else len(text)
        body = text[m.end():min(end, m.end() + 1500)]
        p = re.search(r'\n\s*Proof\b', body)
        if p:
            body = body[:p.start()]
        body = ' '.join(body.split())
        if len(body) > 30:
            thm.append(f'{m.group(1)} {m.group(2) or ""}: {body}')
        if len(thm) >= 60:
            break
    flat = ' '.join(text.split())
    res = []
    for s in re.split(r'(?<=[.!?])\s+(?=[A-Z])', flat):
        if 40 <= len(s) <= 600 and RES.search(s):
            res.append(s)
            if len(res) >= 40:
                break
    fp = []
    for name, rx in FP.items():
        if PRE[name] not in flat:                     # cheap substring test before the regex
            continue
        for m in rx.finditer(flat):
            fp.append([name, flat[max(0, m.start() - 200):m.end() + 200]])
            if len(fp) >= 12:
                break
    return thm, res, fp, len(flat)


def score(r):
    a = (r.get('title') or '') + ' ' + (r.get('abstract') or '')
    return len(RES.findall(a)) + 2 * bool(re.search(r'\b(theorem|prove|lemma|conjecture)', a, re.I))


def main():
    idx = bucket_index()
    recs = [json.loads(l) for l in open(CORPUS)]
    recs = [r for r in recs if r['id'] in idx]
    tier = lambda size: 0 if size <= 2e6 else 1 if size <= 5e6 else 2 if size <= 20e6 else 3
    recs.sort(key=lambda r: (tier(idx[r['id']][2]), -score(r)))    # small files first: text per byte is highest
    outp = os.path.join(OUT, 'results.jsonl')
    done = set()
    if os.path.exists(outp):
        for l in open(outp):
            try:
                done.add(json.loads(l)['id'])
            except Exception:
                pass
    todo = [r for r in recs if r['id'] not in done][:LIMIT]
    total_bytes = sum(idx[r['id']][2] for r in todo)
    log = open(os.path.join(OUT, 'progress.log'), 'a')
    print(f'{time.ctime()}: {len(idx)} PDFs in bucket for 2609-2611, {len(recs)} in corpus, {len(done)} done, '
          f'{len(todo)} to fetch, {total_bytes / 1e9:.1f} GB', file=log, flush=True)
    lock, conv = threading.Lock(), threading.Semaphore(6)
    stats = {'n': 0, 'bytes': 0, 'err': 0, 't0': time.time()}
    fout = open(outp, 'a')

    def work(r):
        aid = r['id']
        name, v, size = idx[aid]
        pdf = os.path.join(TMP, aid + '.pdf')
        try:
            if size > 80e6:
                raise ValueError('too large')
            data = http(GET + urllib.parse.quote(name))
            open(pdf, 'wb').write(data)
            with conv:
                p = subprocess.run(['pdftotext', '-q', '-enc', 'UTF-8', '-l', '120', pdf, '-'],
                                   capture_output=True, timeout=90)
            text = p.stdout.decode('utf-8', 'replace')
            thm, res, fp, nchar = extract(text)
            line = json.dumps({'id': aid, 'v': v, 'nchar': nchar, 'thm': thm, 'res': res, 'fp': fp})
            err = 0
        except Exception as e:
            line = json.dumps({'id': aid, 'error': str(e)[:200]})
            data, err = b'', 1
        finally:
            if os.path.exists(pdf):
                os.remove(pdf)
        with lock:
            fout.write(line + '\n')
            stats['n'] += 1
            stats['bytes'] += len(data)
            stats['err'] += err
            if stats['n'] % 500 == 0:
                fout.flush()
                dt = time.time() - stats['t0']
                print(f"{time.ctime()}: {stats['n']} done, {stats['err']} errors, {stats['n'] / dt:.1f} papers/s, "
                      f"{stats['bytes'] / dt / 1e6:.1f} MB/s", file=log, flush=True)

    with ThreadPoolExecutor(max_workers=24) as ex:
        list(ex.map(work, todo))
    fout.close()
    dt = time.time() - stats['t0']
    print(f"{time.ctime()}: finished {stats['n']} in {dt / 60:.1f} min, {stats['err']} errors", file=log, flush=True)


if __name__ == '__main__':
    main()
