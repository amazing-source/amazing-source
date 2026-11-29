/*
 * census.c -- fast near-symmetry search for regular graphs (n <= 64), used for the census.
 *
 * Finds every permutation pi != id with  mism(pi) <= T,  where
 *     mism(pi) = #{ pairs {i,j} : A(i,j) != A(pi i, pi j) }.
 *
 * Completeness (same parity argument as anchor3.c).  With delta(v) = #{w : A(v,w) != A(pi v, pi w)}
 * we have sum_v delta(v) = 2 mism(pi) and, in a regular graph, delta(v) even.  So pi is exact
 * (delta = 0) at a >= n - T vertices.  Split the vertices into b = floor((a-1)/2) blocks; some
 * block then holds three exact vertices.  We enumerate anchor triples inside blocks only, and
 * for each every image triple.
 *
 * Speed.  Exactness at the anchors sorts the other vertices into 8 adjacency classes, and pi
 * must map class to class.  At every search node, with U = unassigned vertices and X = unused
 * images, any completion satisfies
 *     mism >= cur + sum_{w in U} [ m(w, pi w) + (1/2) sum_classes | |N(w) cap U_c| - |N(pi w) cap X_c| | ]
 * (m = mismatches against already assigned vertices; the last term bounds mismatches among
 * unassigned pairs, each seen from both ends).  Minimising each bracket over the candidates of
 * w gives a lower bound; the search stops as soon as it exceeds T.  Most wrong image triples die
 * at the root without any branching.
 *
 * Pair filter.  The same bound with only two anchors (4 classes) is evaluated once for every
 * anchor pair (va,vb) and image pair (xa,xb).  If it already exceeds T, no permutation within
 * T mismatches is exact at va,vb with those images, so every triple containing that pair is
 * skipped.
 *
 * usage: census T [blocks [pairfilter]] < graph.txt     (graph.txt: n, then n rows of 0/1)
 *        blocks = 0 picks the default; pairfilter = 0 switches the pair filter off (for testing)
 * prints SOL lines (repeats possible; sort -u) and one RESULT line.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>

#define MAXN 64
#define INF 1000000
static int n, T;
static uint8_t A[MAXN][MAXN];
static uint64_t adj[MAXN];

typedef struct {
    uint64_t P[8], Q[8];
    uint8_t cls[MAXN];
    uint8_t m[MAXN][MAXN];
    int8_t pi[MAXN];
    unsigned long long nodes, sols, roots, rootpass;
} Ctx;

static inline int pc(uint64_t x) { return __builtin_popcountll(x); }

/* okpair[va][vb][xa] = bitmask of xb such that (va,vb)->(xa,xb) survives the two-anchor bound */
static uint64_t (*okpair)[MAXN];
static int pairidx[MAXN][MAXN];
static int use_pairfilter = 1;

static int pair_ok(int va, int vb, int xa, int xb, uint64_t all) {
    uint64_t restV = all & ~(1ULL << va) & ~(1ULL << vb), restX = all & ~(1ULL << xa) & ~(1ULL << xb);
    uint64_t P4[4], Q4[4];
    for (int k = 0; k < 4; k++) {
        P4[k] = restV & ((k & 1) ? adj[va] : ~adj[va]) & ((k & 2) ? adj[vb] : ~adj[vb]);
        Q4[k] = restX & ((k & 1) ? adj[xa] : ~adj[xa]) & ((k & 2) ? adj[xb] : ~adj[xb]);
        if (pc(P4[k]) != pc(Q4[k])) return 0;
    }
    uint8_t dX[MAXN][4];
    for (uint64_t t = restX; t; t &= t - 1) { int y = __builtin_ctzll(t); for (int i = 0; i < 4; i++) dX[y][i] = (uint8_t)pc(adj[y] & Q4[i]); }
    long R = 0, lim = 2L * T;
    for (int k = 0; k < 4; k++) {
        for (uint64_t t = P4[k]; t; t &= t - 1) {
            int w = __builtin_ctzll(t), best = INF, dw[4];
            for (int i = 0; i < 4; i++) dw[i] = pc(adj[w] & P4[i]);
            for (uint64_t q = Q4[k]; q; q &= q - 1) {
                int y = __builtin_ctzll(q), h = 0;
                for (int i = 0; i < 4; i++) { int d = dw[i] - (int)dX[y][i]; h += d < 0 ? -d : d; }
                if (h < best) best = h;
            }
            R += best;
            if (R > lim) return 0;
        }
    }
    return 1;
}

static void dfs(Ctx *c, uint64_t U, uint64_t X, int cur, int depth) {
    c->nodes++;
    if (!U) {
        int ident = 1;
        for (int i = 0; i < n; i++) if (c->pi[i] != i) { ident = 0; break; }
        if (!ident && cur <= T) {
            c->sols++;
            #pragma omp critical
            {
                printf("SOL mism=%d pi=", cur);
                for (int i = 0; i < n; i++) printf("%d%s", c->pi[i], i + 1 < n ? "," : "\n");
            }
        }
        return;
    }
    uint64_t UP[8], XQ[8]; int ac[8], nac = 0;
    for (int k = 0; k < 8; k++) { UP[k] = U & c->P[k]; XQ[k] = X & c->Q[k]; if (UP[k]) ac[nac++] = k; }
    uint8_t dU[MAXN][8], dX[MAXN][8];
    for (uint64_t t = U; t; t &= t - 1) { int w = __builtin_ctzll(t); for (int i = 0; i < nac; i++) dU[w][i] = (uint8_t)pc(adj[w] & UP[ac[i]]); }
    for (uint64_t t = X; t; t &= t - 1) { int y = __builtin_ctzll(t); for (int i = 0; i < nac; i++) dX[y][i] = (uint8_t)pc(adj[y] & XQ[ac[i]]); }

    uint16_t cst[MAXN][MAXN];
    int rmin[MAXN];
    long R = 0, lim = 2L * T - 2L * cur;
    for (uint64_t t = U; t; t &= t - 1) {
        int w = __builtin_ctzll(t), best = INF;
        for (uint64_t s = XQ[c->cls[w]]; s; s &= s - 1) {
            int y = __builtin_ctzll(s), h = 0;
            for (int i = 0; i < nac; i++) { int d = (int)dU[w][i] - (int)dX[y][i]; h += d < 0 ? -d : d; }
            int v = 2 * c->m[w][y] + h;
            cst[w][y] = (uint16_t)v;
            if (v < best) best = v;
        }
        rmin[w] = best; R += best;
        if (R > lim) return;
    }
    if (depth == 0) c->rootpass++;

    /* fail-first: vertex with fewest viable images */
    int bw = -1, bcnt = INF, br = -1;
    for (uint64_t t = U; t; t &= t - 1) {
        int w = __builtin_ctzll(t), cnt = 0;
        long base = R - rmin[w];
        for (uint64_t s = XQ[c->cls[w]]; s; s &= s - 1) { int y = __builtin_ctzll(s); if (base + cst[w][y] <= lim) cnt++; }
        if (cnt < bcnt || (cnt == bcnt && rmin[w] > br)) { bcnt = cnt; bw = w; br = rmin[w]; }
    }
    int w = bw;
    long base = R - rmin[w];
    uint64_t U2 = U & ~(1ULL << w);
    uint64_t viable = 0;
    for (uint64_t s = XQ[c->cls[w]]; s; s &= s - 1) { int y = __builtin_ctzll(s); if (base + cst[w][y] <= lim) viable |= 1ULL << y; }
    while (viable) {
        int y = -1, bc = INF;
        for (uint64_t s = viable; s; s &= s - 1) { int z = __builtin_ctzll(s); if (cst[w][z] < bc) { bc = cst[w][z]; y = z; } }
        viable &= ~(1ULL << y);
        uint64_t X2 = X & ~(1ULL << y);
        int ncur = cur + c->m[w][y];
        if (ncur > T) continue;
        for (uint64_t t = U2; t; t &= t - 1) {
            int u = __builtin_ctzll(t);
            uint64_t zs = c->Q[c->cls[u]] & X2 & ((adj[u] >> w & 1) ? ~adj[y] : adj[y]);
            for (; zs; zs &= zs - 1) c->m[u][__builtin_ctzll(zs)]++;
        }
        c->pi[w] = (int8_t)y;
        dfs(c, U2, X2, ncur, depth + 1);
        for (uint64_t t = U2; t; t &= t - 1) {
            int u = __builtin_ctzll(t);
            uint64_t zs = c->Q[c->cls[u]] & X2 & ((adj[u] >> w & 1) ? ~adj[y] : adj[y]);
            for (; zs; zs &= zs - 1) c->m[u][__builtin_ctzll(zs)]--;
        }
    }
    c->pi[w] = -1;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s T [blocks] < graph\n", argv[0]); return 1; }
    T = atoi(argv[1]);
    if (scanf("%d", &n) != 1 || n > MAXN) return 1;
    int deg0 = -1, regular = 1;
    for (int i = 0; i < n; i++) {
        char buf[128];
        if (scanf("%127s", buf) != 1) return 1;
        adj[i] = 0;
        for (int j = 0; j < n; j++) { A[i][j] = buf[j] == '1'; if (A[i][j]) adj[i] |= 1ULL << j; }
        int d = pc(adj[i]);
        if (deg0 < 0) deg0 = d; else if (d != deg0) regular = 0;
    }
    int a = regular ? n - T : n - 2 * T;           /* guaranteed number of exact vertices */
    if (a < 3) { fprintf(stderr, "T too large: only %d exact vertices guaranteed, need 3\n", a); return 2; }
    int b = (a - 1) / 2; if (b < 1) b = 1;
    if (argc > 2) { int bb = atoi(argv[2]); if (bb >= 1 && bb <= b) b = bb; }

    int (*tri)[3] = malloc(sizeof(int[3]) * (size_t)n * n * n / 6 + 64);
    int nt = 0;
    for (int x = 0; x < n; x++) for (int y = x + 1; y < n; y++) for (int z = y + 1; z < n; z++)
        if (x % b == y % b && y % b == z % b) { tri[nt][0] = x; tri[nt][1] = y; tri[nt][2] = z; nt++; }
    uint64_t all = (n == 64) ? ~0ULL : ((1ULL << n) - 1);
    if (argc > 3) use_pairfilter = atoi(argv[3]);

    /* two-anchor filter for every pair inside a block */
    int np = 0;
    for (int x = 0; x < n; x++) for (int y = x + 1; y < n; y++) pairidx[x][y] = pairidx[y][x] = (x % b == y % b) ? np++ : -1;
    okpair = calloc((size_t)np, sizeof(uint64_t[MAXN]));
    unsigned long long pair_tests = 0, pair_pass = 0;
    #pragma omp parallel for schedule(dynamic, 8) reduction(+:pair_tests,pair_pass)
    for (int va = 0; va < n; va++) for (int vb = va + 1; vb < n; vb++) {
        int id = pairidx[va][vb];
        if (id < 0) continue;
        for (int xa = 0; xa < n; xa++) {
            uint64_t mask = 0;
            for (int xb = 0; xb < n; xb++) {
                if (xb == xa || A[xa][xb] != A[va][vb]) continue;
                pair_tests++;
                if (!use_pairfilter || pair_ok(va, vb, xa, xb, all)) { mask |= 1ULL << xb; pair_pass++; }
            }
            okpair[id][xa] = mask;
        }
    }

    unsigned long long nodes = 0, sols = 0, roots = 0, rootpass = 0;
    #pragma omp parallel reduction(+:nodes,sols,roots,rootpass)
    {
        Ctx *c = calloc(1, sizeof(Ctx));
        #pragma omp for schedule(dynamic, 4)
        for (int t = 0; t < nt; t++) {
            int v1 = tri[t][0], v2 = tri[t][1], v3 = tri[t][2];
            uint64_t restV = all & ~(1ULL << v1) & ~(1ULL << v2) & ~(1ULL << v3);
            int ps[8];
            for (int k = 0; k < 8; k++) {
                uint64_t mk = restV;
                mk &= (k & 1) ? adj[v1] : ~adj[v1];
                mk &= (k & 2) ? adj[v2] : ~adj[v2];
                mk &= (k & 4) ? adj[v3] : ~adj[v3];
                c->P[k] = mk; ps[k] = pc(mk);
                for (uint64_t s = mk; s; s &= s - 1) c->cls[__builtin_ctzll(s)] = (uint8_t)k;
            }
            int p12 = pairidx[v1][v2], p13 = pairidx[v1][v3], p23 = pairidx[v2][v3];
            for (int x1 = 0; x1 < n; x1++) for (int x2 = 0; x2 < n; x2++) {
                if (x2 == x1 || !(okpair[p12][x1] >> x2 & 1)) continue;
                uint64_t c3 = okpair[p13][x1] & okpair[p23][x2];
                for (; c3; c3 &= c3 - 1) {
                    int x3 = __builtin_ctzll(c3);
                    if (x3 == x1 || x3 == x2) continue;
                    uint64_t restX = all & ~(1ULL << x1) & ~(1ULL << x2) & ~(1ULL << x3);
                    int ok = 1;
                    for (int k = 0; k < 8 && ok; k++) {
                        uint64_t mk = restX;
                        mk &= (k & 1) ? adj[x1] : ~adj[x1];
                        mk &= (k & 2) ? adj[x2] : ~adj[x2];
                        mk &= (k & 4) ? adj[x3] : ~adj[x3];
                        c->Q[k] = mk; if (pc(mk) != ps[k]) ok = 0;
                    }
                    if (!ok) continue;
                    c->roots++;
                    for (int i = 0; i < n; i++) c->pi[i] = -1;
                    c->pi[v1] = (int8_t)x1; c->pi[v2] = (int8_t)x2; c->pi[v3] = (int8_t)x3;
                    dfs(c, restV, restX, 0, 0);
                }
            }
        }
        nodes += c->nodes; sols += c->sols; roots += c->roots; rootpass += c->rootpass;
        free(c);
    }
    printf("RESULT n=%d T=%d regular=%d exact_guaranteed=%d blocks=%d anchor_triples=%d pair_tests=%llu pair_pass=%llu roots=%llu root_pass=%llu nodes=%llu solutions_with_repeats=%llu\n",
           n, T, regular, a, b, nt, pair_tests, pair_pass, roots, rootpass, nodes, sols);
    return 0;
}
