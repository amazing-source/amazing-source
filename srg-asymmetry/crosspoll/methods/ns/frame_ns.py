#!/usr/bin/env python3
"""Symmetric Nullstellensatz test modulo p for the frame system of srg(2m^2+1, 2m, 1, 2).

Frame: a vertex v, its 2m neighbours on m lines {v, (i,0), (i,1)}, and the 2m(m-1) far vertices,
each labelled by its two neighbours in N(v): a pair of points on different lines. The unknowns are
the edges x_uw among far vertices. The srg conditions, with the frame fixed, are exactly:
  (L) far w, point d:  sum_{far u containing d, u != w} x_uw = c(d, w),
      c = 1 if d lies in w or d is the line-mate of a point of w, otherwise 2;
  (Q) far u != w:      sum_t x_ut x_tw + x_uw + |u cap w| - 2 = 0;
plus x^2 = x (monomials are sets of edges).
A degree-d Nullstellensatz refutation over F_p is sum_i g_i f_i = 1 with deg g_i + deg f_i <= d.
It exists iff no linear L on monomials of degree <= d has L(1) = 1 and L(t f) = 0 for all those
products. The hyperoctahedral group B_m = 2 wr S_m acts; when p does not divide |B_m| = 2^m m!,
an invariant L exists iff any L exists, so L lives on B_m-orbits of monomials.
"""
import sys, itertools, time
from math import comb

class Frame:
    def __init__(self, m):
        self.m = m
        self.P = 2 * m
        fv = []
        for p in range(self.P):
            for q in range(p + 1, self.P):
                if p >> 1 != q >> 1:
                    fv.append((p, q))
        self.fv = fv
        self.n2 = len(fv)
        self.fvi = {v: i for i, v in enumerate(fv)}
        self.var = {}
        self.pairs = []
        for a in range(self.n2):
            for b in range(a + 1, self.n2):
                self.var[(a, b)] = len(self.pairs)
                self.pairs.append((a, b))
        self.nvar = len(self.pairs)
        self.containing = {d: [a for a, (p, q) in enumerate(fv) if d in (p, q)] for d in range(self.P)}

    def x(self, a, b):
        return self.var[(a, b) if a < b else (b, a)]

    def c_L(self, w, d):
        p, q = self.fv[w]
        if d in (p, q) or (d ^ 1) in (p, q):
            return 1
        return 2

    def inter(self, a, b):
        return len(set(self.fv[a]) & set(self.fv[b]))

    # ---------------- canonical form under B_m ----------------
    def canon(self, edges, vmarks=None, pmarks=None):
        vmarks = vmarks or {}
        pmarks = pmarks or {}
        fv = self.fv
        verts = set(vmarks)
        for e in edges:
            a, b = self.pairs[e]
            verts.add(a); verts.add(b)
        verts = sorted(verts)
        lines = set(d >> 1 for d in pmarks)
        for a in verts:
            p, q = fv[a]
            lines.add(p >> 1); lines.add(q >> 1)
        lines = sorted(lines)
        pts = []
        for l in lines:
            pts.append(2 * l); pts.append(2 * l + 1)
        pidx = {p: i for i, p in enumerate(pts)}
        vidx = {a: i for i, a in enumerate(verts)}
        nP, nV = len(pts), len(verts)
        vpts = [(pidx[fv[a][0]], pidx[fv[a][1]]) for a in verts]
        led = []
        for e in edges:
            a, b = self.pairs[e]
            led.append((vidx[a], vidx[b]))
        nE = len(led)
        pv = [[] for _ in range(nP)]
        for i, (x, y) in enumerate(vpts):
            pv[x].append(i); pv[y].append(i)
        ve = [[] for _ in range(nV)]
        for j, (x, y) in enumerate(led):
            ve[x].append(j); ve[y].append(j)
        pc0 = [pmarks.get(p, -1) + 1 for p in pts]
        vc0 = [vmarks.get(a, -1) + 1 for a in verts]
        ec0 = [0] * nE

        def rank(tuples):
            srt = sorted(set(tuples))
            r = {t: i for i, t in enumerate(srt)}
            return [r[t] for t in tuples], len(srt)

        def refine(pc, vc, ec):
            npc = len(set(pc)); nvc = len(set(vc)); nec = len(set(ec))
            while True:
                tp = [(pc[a], pc[a ^ 1], tuple(sorted(vc[v] for v in pv[a]))) for a in range(nP)]
                tv = [(vc[v], tuple(sorted((pc[vpts[v][0]], pc[vpts[v][1]]))),
                       tuple(sorted(ec[j] for j in ve[v]))) for v in range(nV)]
                te = [(ec[j], tuple(sorted((vc[led[j][0]], vc[led[j][1]])))) for j in range(nE)]
                pc2, k1 = rank(tp); vc2, k2 = rank(tv); ec2, k3 = rank(te)
                if k1 == npc and k2 == nvc and k3 == nec:
                    return pc2, vc2, ec2
                pc, vc, ec = pc2, vc2, ec2
                npc, nvc, nec = k1, k2, k3

        nL = len(lines)
        best = [None]

        def leaf(pc, vc, ec):
            keys = [tuple(sorted((pc[2 * i], pc[2 * i + 1]))) for i in range(nL)]
            order = sorted(range(nL), key=lambda i: keys[i])
            r = {li: k for k, li in enumerate(order)}
            lab = [0] * nP
            for i in range(nL):
                a0, a1 = 2 * i, 2 * i + 1
                s0 = 0 if pc[a0] < pc[a1] else 1
                lab[a0] = 2 * r[i] + s0
                lab[a1] = 2 * r[i] + (1 - s0)
            venc = [tuple(sorted((lab[x], lab[y]))) for (x, y) in vpts]
            eenc = tuple(sorted(tuple(sorted((venc[x], venc[y]))) for (x, y) in led))
            menc = tuple(sorted((vmarks[a], venc[vidx[a]]) for a in vmarks))
            penc = tuple(sorted((pmarks[p], lab[pidx[p]]) for p in pmarks))
            code = (nL, eenc, menc, penc)
            if best[0] is None or code < best[0]:
                best[0] = code

        def search(pc, vc, ec):
            pc, vc, ec = refine(pc, vc, ec)
            keys = [tuple(sorted((pc[2 * i], pc[2 * i + 1]))) for i in range(nL)]
            groups = {}
            for i, k in enumerate(keys):
                groups.setdefault(k, []).append(i)
            tied = sorted(k for k, g in groups.items() if len(g) > 1)
            if tied:
                for i in groups[tied[0]]:
                    npc = [2 * c for c in pc]
                    npc[2 * i] += 1; npc[2 * i + 1] += 1
                    search(npc, [2 * c for c in vc], [2 * c for c in ec])
                return
            signtied = [i for i in sorted(range(nL), key=lambda i: keys[i]) if pc[2 * i] == pc[2 * i + 1]]
            if signtied:
                i = signtied[0]
                for a in (2 * i, 2 * i + 1):
                    npc = [2 * c for c in pc]
                    npc[a] += 1
                    search(npc, [2 * c for c in vc], [2 * c for c in ec])
                return
            leaf(pc, vc, ec)

        search(pc0, vc0, ec0)
        return best[0]

    # ---------------- group element (for tests) ----------------
    def act_point(self, g, p):
        perm, sg = g
        i, s = p >> 1, p & 1
        return 2 * perm[i] + (s ^ sg[i])

    def act_vertex(self, g, a):
        p, q = self.fv[a]
        p2, q2 = self.act_point(g, p), self.act_point(g, q)
        return self.fvi[(min(p2, q2), max(p2, q2))]

    def act_edge(self, g, e):
        a, b = self.pairs[e]
        return self.x(self.act_vertex(g, a), self.act_vertex(g, b))


def orbit_reps_under_marks(F, vmarks, pmarks, maxdeg):
    """Representatives of Stab(marks)-orbits of edge sets of size <= maxdeg, by augmentation."""
    reps = {F.canon([], vmarks, pmarks): ()}
    layers = [dict(reps)]
    for k in range(1, maxdeg + 1):
        new = {}
        for S in layers[-1].values():
            Sset = set(S)
            for e in range(F.nvar):
                if e in Sset:
                    continue
                T = tuple(sorted(Sset | {e}))
                c = F.canon(T, vmarks, pmarks)
                if c not in new:
                    new[c] = T
        layers.append(new)
    out = []
    for L in layers:
        out.extend(L.values())
    return out


def build_system(F, d, verbose=True):
    """Rows of the B_m-symmetric degree-d NS system. Returns (rows, keyindex, keydeg)."""
    t0 = time.time()
    keyidx = {}
    keydeg = []
    cache = {}

    def K(S):
        S = tuple(sorted(set(S)))
        k = cache.get(S)
        if k is None:
            c = F.canon(S)
            k = keyidx.get(c)
            if k is None:
                k = len(keydeg); keyidx[c] = k; keydeg.append(len(S))
            cache[S] = k
        return k

    rows = []
    # axiom orbit representatives
    Lreps = {}
    for w in range(F.n2):
        for dpt in range(F.P):
            c = F.canon([], {w: 0}, {dpt: 1})
            if c not in Lreps:
                Lreps[c] = (w, dpt)
    Qreps = {}
    for a in range(F.n2):
        for b in range(a + 1, F.n2):
            c = F.canon([], {a: 0, b: 0}, {})
            if c not in Qreps:
                Qreps[c] = (a, b)
    nLrows = nQrows = 0
    if d >= 1:
        for (w, dpt) in Lreps.values():
            cval = F.c_L(w, dpt)
            us = [u for u in F.containing[dpt] if u != w]
            for t in orbit_reps_under_marks(F, {w: 0}, {dpt: 1}, d - 1):
                row = {}
                for u in us:
                    k = K(t + (F.x(u, w),))
                    row[k] = row.get(k, 0) + 1
                k = K(t)
                row[k] = row.get(k, 0) - cval
                rows.append(row); nLrows += 1
    if d >= 2:
        for (a, b) in Qreps.values():
            const = F.inter(a, b) - 2
            others = [t for t in range(F.n2) if t != a and t != b]
            for t in orbit_reps_under_marks(F, {a: 0, b: 0}, {}, d - 2):
                row = {}
                for s in others:
                    k = K(t + (F.x(a, s), F.x(s, b)))
                    row[k] = row.get(k, 0) + 1
                k = K(t + (F.x(a, b),))
                row[k] = row.get(k, 0) + 1
                k = K(t)
                row[k] = row.get(k, 0) + const
                rows.append(row); nQrows += 1
    K(())
    if verbose:
        print(f"  m={F.m} d={d}: {len(Lreps)} L-orbits, {len(Qreps)} Q-orbits, rows {nLrows}+{nQrows}, "
              f"unknowns {len(keydeg)}, build {time.time() - t0:.1f}s", flush=True)
    return rows, keyidx, keydeg, K(())


def refutes(rows, keydeg, k0, p):
    """True iff the constant monomial (column k0) lies in the F_p row space."""
    # echelon form with pivot = column of largest (degree, index); constant is the minimum column
    order = sorted(range(len(keydeg)), key=lambda k: (keydeg[k], k))
    pos = {k: i for i, k in enumerate(order)}
    piv = {}  # pos -> row dict (keys = positions), leading coeff 1
    for r in rows:
        row = {}
        for k, v in r.items():
            v %= p
            if v:
                row[pos[k]] = v
        while row:
            lead = max(row)
            prow = piv.get(lead)
            if prow is None:
                inv = pow(row[lead], p - 2, p)
                for c in row:
                    row[c] = row[c] * inv % p
                piv[lead] = row
                break
            f = row[lead]
            for c, v in prow.items():
                nv = (row.get(c, 0) - f * v) % p
                if nv:
                    row[c] = nv
                else:
                    row.pop(c, None)
    return pos[k0] in piv, len(piv)


if __name__ == "__main__":
    pass
