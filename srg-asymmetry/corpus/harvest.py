"""Harvest full arXiv metadata (title, abstract, categories, authors, comments) by OAI-PMH datestamp, day by day.
Output: raw/YYYY-MM-DD.jsonl (one JSON record per line), written atomically when the day is complete. Resumable."""
import datetime as dt, json, os, sys, time, urllib.parse, requests
from lxml import etree
BASE = 'https://oaipmh.arxiv.org/oai'
NS = {'o': 'http://www.openarchives.org/OAI/2.0/', 'a': 'http://arxiv.org/OAI/arXiv/'}
S = requests.Session(); S.headers['User-Agent'] = 'metadata-harvest (research use)'
def get(params):
    for attempt in range(8):
        try:
            r = S.get(BASE, params=params, timeout=180)
            if r.status_code == 503:
                wait = int(r.headers.get('Retry-After', '20')); print('  503, waiting', wait, flush=True); time.sleep(wait); continue
            r.raise_for_status(); return r.content
        except Exception as e:
            print('  error', repr(e)[:120], 'retry', attempt, flush=True); time.sleep(10 * (attempt + 1))
    raise RuntimeError('giving up')
def text(el, path):
    x = el.find(path, NS)
    return ' '.join(x.text.split()) if x is not None and x.text else ''
def harvest_day(day):
    out = f'raw/{day}.jsonl'
    if os.path.exists(out): return 0
    params = {'verb': 'ListRecords', 'metadataPrefix': 'arXiv', 'from': day, 'until': day}
    recs, pages = [], 0
    while True:
        root = etree.fromstring(get(params)); pages += 1
        err = root.find('o:error', NS)
        if err is not None:
            if err.get('code') == 'noRecordsMatch': break
            raise RuntimeError(err.text)
        for rec in root.iterfind('.//o:record', NS):
            h = rec.find('o:header', NS)
            if h.get('status') == 'deleted': continue
            m = rec.find('.//a:arXiv', NS)
            if m is None: continue
            authors = []
            for a in m.iterfind('a:authors/a:author', NS):
                authors.append(' '.join(t for t in (text(a, 'a:forenames'), text(a, 'a:keyname'), text(a, 'a:suffix')) if t))
            recs.append({'id': text(m, 'a:id'), 'datestamp': text(h, 'o:datestamp'), 'created': text(m, 'a:created'),
                         'updated': text(m, 'a:updated'), 'title': text(m, 'a:title'), 'categories': text(m, 'a:categories'),
                         'abstract': text(m, 'a:abstract'), 'comments': text(m, 'a:comments'), 'msc': text(m, 'a:msc-class'),
                         'acm': text(m, 'a:acm-class'), 'journal': text(m, 'a:journal-ref'), 'doi': text(m, 'a:doi'),
                         'authors': authors})
        tok = root.find('.//o:resumptionToken', NS)
        if tok is None or not (tok.text or '').strip(): break
        params = {'verb': 'ListRecords', 'resumptionToken': urllib.parse.unquote(tok.text.strip())}
        time.sleep(1)
    with open(out + '.tmp', 'w') as f:
        for r in recs: f.write(json.dumps(r, ensure_ascii=False) + '\n')
    os.replace(out + '.tmp', out)
    return len(recs), pages
start, end = (dt.date.fromisoformat(x) for x in sys.argv[1:3])
days = [start + dt.timedelta(d) for d in range((end - start).days + 1)]
if len(sys.argv) > 3 and sys.argv[3] == 'reverse': days.reverse()
for d in days:
    t0 = time.time(); res = harvest_day(d.isoformat())
    print(d, res, f'{time.time() - t0:.0f}s', flush=True)
print('DONE', flush=True)
