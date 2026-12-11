#!/usr/bin/env python3
"""make_shards.py TALLY NWORKERS OUTDIR [PART_HOURS]

Split the g = 36 production run into parts of about PART_HOURS CPU-hours (default 1.5) and deal them out to NWORKERS
cost-balanced work lists OUTDIR/wNNN.txt, one line "X B K M" per part.

TALLY holds the enum36 orbit lines ("ORB x b ... acc= R22= DISC= R21= R20= R19- = ...") of a full stage-3 run over
orbits_all.txt.  Orbits with acc = 0 have no work.

Cost model, measured on one core (Xeon 2.3 GHz, PGO builds):
  R22 0.79 ms, R21 0.87 ms, R20 12.6 ms each.
  R19- 30 ms in orbits with |Stab| <= 2, 1.0 s otherwise (symmetric orbits; rank <= 18 leaves are only logged).
  Plus a per-part overhead: every part streams the whole orbit through route36, about 1.15e-7 s per accepted leaf.
"""
import sys, math, os, heapq

def parse(path):
    orbs = []
    for line in open(path):
        if not line.lstrip('#').startswith('ORB'):
            continue
        f = line.lstrip('#').split()
        x, b = int(f[1]), int(f[2])
        kv = dict(t.split('=', 1) for t in f[3:] if '=' in t)
        orbs.append((x, b, int(kv['stab']), int(kv['acc']), int(kv['R22']), int(kv['DISC']),
                     int(kv['R21']), int(kv['R20']), int(kv['R19-'])))
    return orbs

def main():
    tally, nw, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    ph = float(sys.argv[4]) if len(sys.argv) > 4 else 1.5
    orbs = parse(tally)
    parts = []
    tot = 0.0
    for (x, b, stab, acc, r22, disc, r21, r20, r19) in orbs:
        if acc == 0:
            continue
        c19 = 0.03 if stab <= 2 else 1.0
        work = 0.79e-3 * r22 + 0.87e-3 * r21 + 12.6e-3 * r20 + c19 * r19
        over = 1.15e-7 * acc
        m = max(1, math.ceil(work / (ph * 3600.0 - over))) if ph * 3600.0 > 2 * over else max(1, math.ceil(work / (ph * 3600.0)))
        for k in range(m):
            parts.append((work / m + over, x, b, k, m))
        tot += work + m * over
    parts.sort(reverse=True)
    heap = [(0.0, i, []) for i in range(nw)]
    heapq.heapify(heap)
    for p in parts:
        load, i, lst = heapq.heappop(heap)
        lst.append(p)
        heapq.heappush(heap, (load + p[0], i, lst))
    os.makedirs(out, exist_ok=True)
    loads = []
    for load, i, lst in sorted(heap, key=lambda t: t[1]):
        with open(os.path.join(out, 'w%03d.txt' % i), 'w') as fh:
            for (_, x, b, k, m) in lst:
                fh.write('%d %d %d %d\n' % (x, b, k, m))
        loads.append(load)
    print('orbits with work %d, parts %d, total %.1f CPU-days; per worker max %.1f h, min %.1f h (4 cores: wall ~%.1f h)'
          % (sum(1 for o in orbs if o[3] > 0), len(parts), tot / 86400, max(loads) / 3600, min(loads) / 3600, max(loads) / 3600 / 4))

if __name__ == '__main__':
    main()
