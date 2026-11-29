"""
Two-graph parents of strongly regular graphs.

Every SRG with k = 2*mu ("descendant") or n = 2(2k - lambda - mu) ("section") lives inside a
regular two-graph Omega = a switching class of graphs = a set of equiangular lines.

  descendant:  Gamma + isolated vertex  is in the switching class;   Aut(Gamma) = point stabiliser in Aut(Omega)
  section:     Gamma itself is in the switching class;                Aut(Gamma) = stabiliser of the section

How the two-graph is identified (fast method).  Isolating a point v of Omega by switching and
deleting it gives the descendant Gamma_v, an SRG on N-1 vertices.  Two points are in the same
orbit of Aut(Omega) iff their descendants are isomorphic, so
      |Aut(Omega)| = |orbit of v| * |Aut(Gamma_v)|      (checked for every v),
and a two-graph is pinned down by the set of its descendants.  A section is located by taking
one of its descendants and looking it up.  Only (N-1)-vertex canonical forms are needed.
(For N = 50 no descendant catalogue is available, so the double cover D(Omega) -- the Taylor
graph on 2N vertices, |Aut(Omega)| = |Aut(D)|/2 -- is used instead.)

Writes results/twograph_parents.csv and prints summaries.
"""
import subprocess, sys, os, csv, collections
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
G6 = os.path.join(ROOT, 'g6')
RES = os.path.join(ROOT, 'results')
os.makedirs(RES, exist_ok=True)

# family -> (N = number of points of the two-graph, mode)
#   mode 'desc'  : add an isolated vertex
#   mode 'sect'  : use graph as is
#   mode 'sectc' : use the complement (so that all families on N points land in the same spectrum type)
#   mode 'descc' : complement, then add an isolated vertex
FAMILIES = {
    '5-2-0-1':   (6,  'desc'),
    '9-4-1-2':   (10, 'desc'),
    '10-3-0-1':  (10, 'sect'),
    '13-6-2-3':  (14, 'desc'),
    '15-6-1-3':  (16, 'descc'),
    '16-6-2-2':  (16, 'sect'),
    '16-5-0-2':  (16, 'sectc'),
    '17-8-3-4':  (18, 'desc'),
    '25-12-5-6': (26, 'desc'),
    '26-10-3-4': (26, 'sect'),
    '27-10-1-5': (28, 'descc'),
    '28-12-6-4': (28, 'sect'),
    '29-14-6-7': (30, 'desc'),
    '35-18-9-9': (36, 'desc'),
    '36-15-6-6': (36, 'sect'),
    '36-14-4-6': (36, 'sectc'),
    '37-18-8-9': (38, 'desc'),
    '50-21-8-9': (50, 'sect'),
}


def read_g6(path):
    out = []
    for line in open(path):
        s = line.strip()
        if not s:
            continue
        b = s.encode()
        if b[0] == 126:
            n = ((b[1] - 63) << 12) | ((b[2] - 63) << 6) | (b[3] - 63)
            data = b[4:]
        else:
            n = b[0] - 63
            data = b[1:]
        bits = np.unpackbits(((np.frombuffer(data, dtype=np.uint8) - 63) << 2).astype(np.uint8).reshape(-1, 1), axis=1)[:, :6].reshape(-1)
        A = np.zeros((n, n), dtype=np.uint8)
        iu = np.triu_indices(n, 1)
        # graph6 order: (0,1),(0,2),(1,2),(0,3),... i.e. column-major upper triangle
        order = np.lexsort((iu[0], iu[1]))
        A[iu[0][order], iu[1][order]] = bits[:len(order)]
        A |= A.T
        out.append(A)
    return out


def to_g6(A):
    n = len(A)
    iu = np.triu_indices(n, 1)
    order = np.lexsort((iu[0], iu[1]))
    bits = A[iu[0][order], iu[1][order]].astype(np.uint8)
    pad = (-len(bits)) % 6
    if pad:
        bits = np.concatenate([bits, np.zeros(pad, dtype=np.uint8)])
    vals = bits.reshape(-1, 6) @ np.array([32, 16, 8, 4, 2, 1], dtype=np.uint8)
    body = bytes((vals + 63).astype(np.uint8))
    if n < 63:
        head = bytes([63 + n])
    else:
        head = bytes([126, 63 + (n >> 12 & 63), 63 + (n >> 6 & 63), 63 + (n & 63)])
    return (head + body).decode()


def double_cover(A):
    """Taylor double cover of the two-graph containing the graph with adjacency A."""
    n = len(A)
    off = 1 - A - np.eye(n, dtype=np.uint8)
    D = np.zeros((2 * n, 2 * n), dtype=np.uint8)
    D[0::2, 0::2] = A
    D[1::2, 1::2] = A
    D[0::2, 1::2] = off
    D[1::2, 0::2] = off
    return D


def member_of_twograph(A, mode):
    n = len(A)
    if mode == 'descc':
        A = (1 - A - np.eye(n, dtype=np.uint8)).astype(np.uint8)
        mode = 'desc'
    if mode == 'desc':
        B = np.zeros((n + 1, n + 1), dtype=np.uint8)
        B[:n, :n] = A
        return B
    if mode == 'sectc':
        return (1 - A - np.eye(n, dtype=np.uint8)).astype(np.uint8)
    return A


def labelg(g6_lines):
    p = subprocess.run(['nauty-labelg', '-q'], input=('\n'.join(g6_lines) + '\n').encode(), capture_output=True)
    return p.stdout.decode().split()


def dreadnaut_groups(mats):
    """(group order, number of orbits) for each adjacency matrix, via dreadnaut."""
    parts = []
    for A in mats:
        n = len(A)
        rows = []
        for i in range(n):
            nb = np.nonzero(A[i, i + 1:])[0] + i + 1
            rows.append(f"{i}:" + ' '.join(map(str, nb)))
        parts.append(f"n={n} g\n" + ';\n'.join(rows) + ".\nx\n")
    p = subprocess.run(['dreadnaut'], input=''.join(parts).encode(), capture_output=True)
    res = []
    for line in p.stdout.decode().split('\n'):
        if 'grpsize=' in line:
            orb = int(line.split('orbit')[0].strip().split()[-1])
            gs = line.split('grpsize=')[1].split(';')[0].strip()
            res.append((int(float(gs)) if 'e' in gs.lower() else int(gs), orb))
    assert len(res) == len(mats), (len(res), len(mats))
    return res


def comp(A):
    return (1 - A - np.eye(len(A), dtype=np.uint8)).astype(np.uint8)


def switch_isolate(M, v):
    """Switch M with respect to the neighbourhood of v (v becomes isolated) and delete v."""
    s = M[v].astype(bool)
    T = M ^ (s[:, None] ^ s[None, :]).astype(np.uint8)
    assert T[v].sum() == 0
    keep = np.array([i for i in range(len(M)) if i != v])
    return T[np.ix_(keep, keep)]


# N -> (descendant family, mode), [(section family, mode), ...]
WORLDS = {
    6:  (('5-2-0-1', 'desc'), []),
    10: (('9-4-1-2', 'desc'), [('10-3-0-1', 'sect')]),
    14: (('13-6-2-3', 'desc'), []),
    16: (('15-6-1-3', 'descc'), [('16-6-2-2', 'sect'), ('16-5-0-2', 'sectc')]),
    18: (('17-8-3-4', 'desc'), []),
    26: (('25-12-5-6', 'desc'), [('26-10-3-4', 'sect')]),
    28: (('27-10-1-5', 'descc'), [('28-12-6-4', 'sect')]),
    30: (('29-14-6-7', 'desc'), []),
    36: (('35-18-9-9', 'desc'), [('36-15-6-6', 'sect'), ('36-14-4-6', 'sectc')]),
    38: (('37-18-8-9', 'desc'), []),
}


def main():
    worlds = [int(x) for x in sys.argv[1:]] or list(WORLDS) + [50]
    rows, tgrows = [], []
    for N in worlds:
        if N == 50:
            fam = '50-21-8-9'
            mats = read_g6(os.path.join(G6, fam + '.g6'))
            grp = dreadnaut_groups(mats)
            covers = [double_cover(A) for A in mats]
            p = subprocess.run(['nauty-labelg', '-q', '-t'], input=('\n'.join(to_g6(D) for D in covers) + '\n').encode(), capture_output=True)
            canon = p.stdout.decode().split()
            reps = {}
            for c, D in zip(canon, covers):
                reps.setdefault(c, D)
            keys = list(reps)
            cg = dreadnaut_groups([reps[k] for k in keys])
            name = {k: f"T50.{i+1}" for i, k in enumerate(keys)}
            for k, (gs, orb) in zip(keys, cg):
                tgrows.append([50, name[k], gs // 2, orb // 2 if orb % 2 == 0 else orb, 'n/a', sum(1 for c in canon if c == k)])
            ginfo = dict(zip(keys, cg))
            for i, c in enumerate(canon):
                rows.append([fam, i + 1, grp[i][0], grp[i][1], 50, name[c], ginfo[c][0] // 2, 'section'])
            print(f"N=50: {len(mats)} sections in {len(keys)} two-graphs (cover method)", flush=True)
            continue
        (dfam, dmode), sects = WORLDS[N]
        dm = read_g6(os.path.join(G6, dfam + '.g6'))
        dgrp = dreadnaut_groups(dm)
        norm = [comp(A) if dmode == 'descc' else A for A in dm]
        dcanon = labelg([to_g6(A) for A in norm])
        index = {c: i for i, c in enumerate(dcanon)}
        assert len(index) == len(dm)
        tg_of = [None] * len(dm)
        ntg = 0
        missing = 0
        tginfo = {}
        for i in range(len(dm)):
            if tg_of[i] is not None:
                continue
            ntg += 1
            name = f"T{N}.{ntg}"
            M = np.zeros((N, N), dtype=np.uint8)
            M[:N - 1, :N - 1] = norm[i]
            desc = [dcanon[i]] + labelg([to_g6(switch_isolate(M, v)) for v in range(N - 1)])
            cnt = collections.Counter(desc)
            orders = set()
            for c, mult in cnt.items():
                if c in index:
                    j = index[c]
                    assert tg_of[j] is None or tg_of[j] == name
                    tg_of[j] = name
                    orders.add(mult * dgrp[j][0])
                else:
                    missing += 1
            assert len(orders) == 1, (name, orders)     # orbit-stabiliser consistency check
            tginfo[name] = (orders.pop(), len(cnt))
        for i in range(len(dm)):
            a, o = tginfo[tg_of[i]]
            rows.append([dfam, i + 1, dgrp[i][0], dgrp[i][1], N, tg_of[i], a, 'descendant'])
        nsec = collections.Counter()
        for sfam, smode in sects:
            sm = read_g6(os.path.join(G6, sfam + '.g6'))
            sgrp = dreadnaut_groups(sm)
            dc = labelg([to_g6(switch_isolate(comp(A) if smode == 'sectc' else A, 0)) for A in sm])
            for i, c in enumerate(dc):
                t = tg_of[index[c]]
                nsec[(t, sfam)] += 1
                rows.append([sfam, i + 1, sgrp[i][0], sgrp[i][1], N, t, tginfo[t][0], 'section'])
        for name, (a, o) in tginfo.items():
            tgrows.append([N, name, a, o, sum(1 for t in tg_of if t == name),
                           ';'.join(f"{sf}:{nsec[(name, sf)]}" for sf, _ in sects)])
        print(f"N={N}: {len(dm)} descendants ({dfam}) -> {ntg} two-graphs; "
              f"descendant classes not in catalogue: {missing}; "
              f"sum of point-orbits = {sum(o for a, o in tginfo.values())}", flush=True)
    mode = 'w'
    with open(os.path.join(RES, 'twograph_parents.csv'), mode, newline='') as f:
        w = csv.writer(f)
        w.writerow(['family', 'index', 'aut_srg', 'orbits_srg', 'N', 'twograph', 'aut_twograph', 'role'])
        w.writerows(rows)
    with open(os.path.join(RES, 'twographs.csv'), mode, newline='') as f:
        w = csv.writer(f)
        w.writerow(['N', 'twograph', 'aut_twograph', 'point_orbits', 'descendants_in_catalogue', 'sections'])
        w.writerows(tgrows)


if __name__ == '__main__':
    main()
