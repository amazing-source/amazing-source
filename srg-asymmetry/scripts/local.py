"""
Where does asymmetry become visible?

In a strongly regular graph every vertex has the same degree, every edge the same number of
triangles, every non-edge the same number of common neighbours: all 1-, 2- and 3-vertex
statistics agree, so no vertex can be told from another at that level.
The first place two vertices CAN differ is in the *shape* of their neighbourhood:

  first subconstituent   G1(v) = graph induced on the neighbours of v      (lambda-regular, k vertices)
  second subconstituent  G2(v) = graph induced on the non-neighbours of v  ((k-mu)-regular)

Vertices in one orbit of Aut(G) have isomorphic G1 and G2.  For each graph we count how many
isomorphism types of G1, of G2 and of the pair (G1,G2) occur, and compare with the number of
orbits.  For an asymmetric graph "types = n" means: every vertex is already singled out by
the shape of what it sees.

Writes results/local_types.csv
"""
import os, sys, csv, subprocess, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg

ROOT = tg.ROOT
FAMS = ['25-12-5-6', '26-10-3-4', '28-12-6-4', '29-14-6-7', '35-18-9-9', '36-14-4-6', '36-15-6-6',
        '37-18-8-9', '40-12-2-4', '45-12-3-3', '50-21-8-9', '64-18-2-6']


def main():
    fams = sys.argv[1:] or FAMS
    out = open(os.path.join(tg.RES, 'local_types.csv'), 'a' if sys.argv[1:] else 'w', newline='')
    w = csv.writer(out)
    if not sys.argv[1:]:
        w.writerow(['family', 'index', 'aut', 'orbits', 'types_G1', 'types_G2', 'types_pair', 'k4_values'])
    for fam in fams:
        mats = tg.read_g6(os.path.join(tg.G6, fam + '.g6'))
        grp = tg.dreadnaut_groups(mats)
        g1, g2, k4 = [], [], []
        for A in mats:
            n = len(A)
            for v in range(n):
                nb = np.nonzero(A[v])[0]
                non = np.nonzero(1 - A[v])[0]
                non = non[non != v]
                S1 = A[np.ix_(nb, nb)]
                g1.append(tg.to_g6(S1))
                g2.append(tg.to_g6(A[np.ix_(non, non)]))
                S = S1.astype(np.int64)
                k4.append(int(np.trace(S @ S @ S)) // 6)
        c1 = tg.labelg(g1)
        c2 = tg.labelg(g2)
        pos = 0
        for i, A in enumerate(mats):
            n = len(A)
            a = c1[pos:pos + n]; b = c2[pos:pos + n]; kk = k4[pos:pos + n]
            pos += n
            w.writerow([fam, i + 1, grp[i][0], grp[i][1], len(set(a)), len(set(b)), len(set(zip(a, b))), len(set(kk))])
        out.flush()
        print(fam, 'done', len(mats), flush=True)
    out.close()


if __name__ == '__main__':
    main()
