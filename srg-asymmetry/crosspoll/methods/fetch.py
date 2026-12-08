import json, os, subprocess, sys, urllib.request, time
IDS = """2611.35799 2610.36196 2609.05421 2610.03214 2609.05690 2609.00706 2609.10579 2611.11577 2610.37691 2609.35847
2611.04599 2609.10585 2609.04497 2611.31760 2611.06917 2611.21188 2610.13100 2611.21506 2611.18358 2610.21169
2610.33567 2609.26996 2609.28243 2611.07280 2611.06780 2609.17215 2611.17569 2610.00916 2609.05555 2610.24518
2610.06535 2611.05046 2609.34029""".split()
idx = json.load(open(sys.argv[1])) if len(sys.argv) > 1 and os.path.exists(sys.argv[1]) else {}
UA = {'User-Agent': 'metadata-harvest (research use)'}
ok = 0
for aid in IDS:
    out = f'methods/full/{aid}.txt'
    if os.path.exists(out) and os.path.getsize(out) > 2000: ok += 1; continue
    names = [idx[aid][0]] if aid in idx else [f'arxiv/arxiv/pdf/{aid[:4]}/{aid}v{v}.pdf' for v in (3, 2, 1)]
    for name in names:
        try:
            with urllib.request.urlopen(urllib.request.Request('https://storage.googleapis.com/arxiv-dataset/' + name, headers=UA), timeout=120) as r:
                data = r.read()
            pdf = f'methods/pdf/{aid}.pdf'; open(pdf, 'wb').write(data)
            p = subprocess.run(['pdftotext', '-q', '-enc', 'UTF-8', '-l', '120', pdf, out], timeout=300)
            os.remove(pdf)
            if os.path.exists(out) and os.path.getsize(out) > 2000: ok += 1; print('ok', aid, name.rsplit('/',1)[1], os.path.getsize(out)); break
        except Exception as e:
            continue
    else:
        print('MISSING', aid)
print('fetched', ok, 'of', len(IDS))
