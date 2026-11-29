"""
sts_canon.py RAW... -> canonical block graphs of the Steiner triple systems in the raw files.

Writes  sts19/classes.g6   one canonical graph6 per isomorphism class (order of first appearance)
        sts19/classes.txt  the corresponding system "a,b,c;..." (first representative seen)
and prints how many classes were seen once, twice, ... (for a capture-recapture estimate).
For v > 15 the block graph determines the system, so graph isomorphism = system isomorphism.
"""
import sys, os, collections, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sts_tools as st, twograph as tg

def main():
    out_dir = os.path.dirname(os.path.abspath(sys.argv[1]))
    lines = []
    for p in sys.argv[1:]:
        lines += [l.strip() for l in open(p) if l.strip()]
    g6 = [tg.to_g6(st.block_graph(st.parse_sts(l))) for l in lines]
    canon = tg.labelg(g6)
    cnt = collections.Counter(canon); first = {}
    for l, c in zip(lines, canon): first.setdefault(c, l)
    with open(os.path.join(out_dir, 'classes.g6'), 'w') as f, open(os.path.join(out_dir, 'classes.txt'), 'w') as h:
        for c, l in first.items(): f.write(c + '\n'); h.write(l + '\n')
    hist = collections.Counter(cnt.values())
    n = len(lines); d = len(cnt); f1 = hist.get(1, 0); f2 = hist.get(2, 0)
    chao = d + f1 * f1 / (2 * f2) if f2 else float('inf')
    print(f'{n} systems, {d} classes; seen once {f1}, twice {f2}; Chao1 estimate of the total {chao:.0f}')
    print('multiplicity histogram:', sorted(hist.items())[:15])

if __name__ == '__main__':
    main()
