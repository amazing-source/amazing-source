/*
 * trade.c -- census2.c generalised to two graphs: finds every bijection pi from V(G) to V(H) with
 *     #{ pairs {i,j} : A_G(i,j) != A_H(pi i, pi j) } <= T ,
 * i.e. every way of turning G into a copy of H by changing at most T vertex pairs ("trades").
 * G and H must be regular of the same degree; the parity argument is unchanged, so the search
 * is complete for T <= n - 3.  With G = H this is census2 without the inverse-symmetry shortcut
 * and without discarding the identity.
 *
 * usage: trade T [blocks|ramsey|auto] < two graphs (each: n, then n rows of 0/1)
 *
 * --- original header of census2.c follows ---
 * census2.c -- optimised version of census.c (same search, same completeness argument).
 *
 * Finds every permutation pi != id of a regular graph (n <= 64) with mism(pi) <= T.
 * See census.c for the method.  Differences:
 *
 *  1. The root bound of every image triple is evaluated by a specialised routine: the class
 *     degree vectors of the anchor side are computed once per anchor triple, classes are visited
 *     smallest first, and the L1 distance of two 8-entry degree vectors is one SSE2 instruction.
 *  2. Inverse symmetry.  mism(pi) = mism(pi^-1), and pi is exact at v with image x iff pi^-1 is
 *     exact at x with image v.  If the image triple X is itself an anchor triple and sorts
 *     before the anchor triple V, the pair is skipped: pi^-1 is found from anchor X with image V.
 *     Every solution is therefore printed together with its inverse.
 *  3. Anchor families.  "blocks" (default): triples inside b = floor((a-1)/2) blocks, valid for
 *     a >= 3 guaranteed exact vertices.  "ramsey": all triangles and all independent triples,
 *     valid for a >= 6 because any 6 vertices contain one (R(3,3) = 6); this family is closed
 *     under images, so the inverse symmetry halves the work.
 *
 * usage: census2 T [family] < graph.txt      family: blocks | ramsey | auto (default)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <emmintrin.h>
#include <omp.h>

#define MAXN 64
#define INF 1000000
static int n, T, nblocks, fam_ramsey;
static uint8_t A[MAXN][MAXN], AH[MAXN][MAXN];
static uint64_t adj[MAXN], adjH[MAXN];

typedef struct {
    uint64_t P[8], Q[8];
    uint8_t cls[MAXN];
    uint8_t m[MAXN][MAXN];
    int8_t pi[MAXN];
    uint64_t dU0[MAXN];
    int order[8];
    unsigned long long nodes, sols, roots, rootpass;
} Ctx;

static inline int pc(uint64_t x) { return __builtin_popcountll(x); }
static inline int sad8(uint64_t a, uint64_t b) {
    return _mm_cvtsi128_si32(_mm_sad_epu8(_mm_cvtsi64_si128((long long)a), _mm_cvtsi64_si128((long long)b)));
}
static inline uint64_t degvec(uint64_t nb, const uint64_t *cl) {
    uint64_t v = 0;
    for (int k = 0; k < 8; k++) v |= (uint64_t)pc(nb & cl[k]) << (8 * k);
    return v;
}
static inline int in_family(int x, int y, int z) {      /* is {x,y,z} an anchor triple? */
    if (fam_ramsey) return A[x][y] == A[x][z] && A[x][y] == A[y][z];
    return x % nblocks == y % nblocks && y % nblocks == z % nblocks;
}

static void report(Ctx *c, int cur) {
    if (cur > T) return;
    c->sols++;
    #pragma omp critical
    {
        printf("SOL mism=%d pi=", cur);
        for (int i = 0; i < n; i++) printf("%d%s", c->pi[i], i + 1 < n ? "," : "\n");
    }
}

static void dfs(Ctx *c, uint64_t U, uint64_t X, int cur) {
    c->nodes++;
    if (!U) { report(c, cur); return; }
    uint64_t UP[8], XQ[8];
    for (int k = 0; k < 8; k++) { UP[k] = U & c->P[k]; XQ[k] = X & c->Q[k]; }
    uint64_t dU[MAXN], dX[MAXN];
    for (uint64_t t = U; t; t &= t - 1) { int w = __builtin_ctzll(t); dU[w] = degvec(adj[w], UP); }
    for (uint64_t t = X; t; t &= t - 1) { int y = __builtin_ctzll(t); dX[y] = degvec(adjH[y], XQ); }

    uint16_t cst[MAXN][MAXN];
    int rmin[MAXN];
    long R = 0, lim = 2L * T - 2L * cur;
    for (uint64_t t = U; t; t &= t - 1) {
        int w = __builtin_ctzll(t), best = INF;
        for (uint64_t s = XQ[c->cls[w]]; s; s &= s - 1) {
            int y = __builtin_ctzll(s);
            int v = 2 * c->m[w][y] + sad8(dU[w], dX[y]);
            cst[w][y] = (uint16_t)v;
            if (v < best) best = v;
        }
        rmin[w] = best; R += best;
        if (R > lim) return;
    }
    int bw = -1, bcnt = INF, br = -1;
    for (uint64_t t = U; t; t &= t - 1) {
        int w = __builtin_ctzll(t), cnt = 0;
        long base = R - rmin[w];
        for (uint64_t s = XQ[c->cls[w]]; s; s &= s - 1) { int y = __builtin_ctzll(s); if (base + cst[w][y] <= lim) cnt++; }
        if (cnt < bcnt || (cnt == bcnt && rmin[w] > br)) { bcnt = cnt; bw = w; br = rmin[w]; }
    }
    int w = bw;
    long base = R - rmin[w];
    uint64_t U2 = U & ~(1ULL << w), viable = 0;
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
            uint64_t zs = c->Q[c->cls[u]] & X2 & ((adj[u] >> w & 1) ? ~adjH[y] : adjH[y]);
            for (; zs; zs &= zs - 1) c->m[u][__builtin_ctzll(zs)]++;
        }
        c->pi[w] = (int8_t)y;
        dfs(c, U2, X2, ncur);
        for (uint64_t t = U2; t; t &= t - 1) {
            int u = __builtin_ctzll(t);
            uint64_t zs = c->Q[c->cls[u]] & X2 & ((adj[u] >> w & 1) ? ~adjH[y] : adjH[y]);
            for (; zs; zs &= zs - 1) c->m[u][__builtin_ctzll(zs)]--;
        }
    }
    c->pi[w] = -1;
}

/* root bound for one image triple; classes in increasing size, image degree vectors on demand */
static inline int root_ok(Ctx *c) {
    long R = 0, lim = 2L * T;
    uint64_t dX[MAXN];
    for (int i = 0; i < 8; i++) {
        int k = c->order[i];
        uint64_t Pk = c->P[k], Qk = c->Q[k];
        if (!Pk) continue;
        for (uint64_t s = Qk; s; s &= s - 1) { int y = __builtin_ctzll(s); dX[y] = degvec(adjH[y], c->Q); }
        for (uint64_t t = Pk; t; t &= t - 1) {
            int w = __builtin_ctzll(t), best = INF;
            uint64_t dw = c->dU0[w];
            for (uint64_t s = Qk; s; s &= s - 1) { int v = sad8(dw, dX[__builtin_ctzll(s)]); if (v < best) best = v; }
            R += best;
            if (R > lim) return 0;
        }
    }
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s T [blocks|ramsey|auto] < graph\n", argv[0]); return 1; }
    T = atoi(argv[1]);
    const char *fam = argc > 2 ? argv[2] : "auto";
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
    {
        int n2; if (scanf("%d", &n2) != 1 || n2 != n) { fprintf(stderr, "second graph missing or of different order\n"); return 1; }
        for (int i = 0; i < n; i++) {
            char buf[128];
            if (scanf("%127s", buf) != 1) return 1;
            adjH[i] = 0;
            for (int j = 0; j < n; j++) { AH[i][j] = buf[j] == '1'; if (AH[i][j]) adjH[i] |= 1ULL << j; }
            if (pc(adjH[i]) != deg0) regular = 0;
        }
    }
    int a = regular ? n - T : n - 2 * T;
    if (a < 3) { fprintf(stderr, "T too large: only %d exact vertices guaranteed, need 3\n", a); return 2; }
    nblocks = (a - 1) / 2; if (nblocks < 1) nblocks = 1;
    fam_ramsey = 0;
    if (!strcmp(fam, "ramsey")) { if (a < 6) { fprintf(stderr, "ramsey family needs 6 exact vertices, have %d\n", a); return 2; } fam_ramsey = 1; }
    else if (!strcmp(fam, "auto")) fam_ramsey = (a >= 6 && nblocks <= 2);

    int (*tri)[3] = malloc(sizeof(int[3]) * ((size_t)n * n * n / 6 + 64));
    int nt = 0;
    for (int x = 0; x < n; x++) for (int y = x + 1; y < n; y++) for (int z = y + 1; z < n; z++)
        if (in_family(x, y, z)) { tri[nt][0] = x; tri[nt][1] = y; tri[nt][2] = z; nt++; }
    uint64_t all = (n == 64) ? ~0ULL : ((1ULL << n) - 1);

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
            for (uint64_t s = restV; s; s &= s - 1) { int w = __builtin_ctzll(s); c->dU0[w] = degvec(adj[w], c->P); }
            for (int i = 0; i < 8; i++) c->order[i] = i;
            for (int i = 0; i < 8; i++) for (int j = i + 1; j < 8; j++)
                if (ps[c->order[j]] < ps[c->order[i]]) { int tmp = c->order[i]; c->order[i] = c->order[j]; c->order[j] = tmp; }
            for (int x1 = 0; x1 < n; x1++) for (int x2 = 0; x2 < n; x2++) {
                if (x2 == x1 || AH[x1][x2] != A[v1][v2]) continue;
                for (int x3 = 0; x3 < n; x3++) {
                    if (x3 == x1 || x3 == x2 || AH[x1][x3] != A[v1][v3] || AH[x2][x3] != A[v2][v3]) continue;
                    uint64_t restX = all & ~(1ULL << x1) & ~(1ULL << x2) & ~(1ULL << x3);
                    int ok = 1;
                    for (int k = 0; k < 8 && ok; k++) {
                        uint64_t mk = restX;
                        mk &= (k & 1) ? adjH[x1] : ~adjH[x1];
                        mk &= (k & 2) ? adjH[x2] : ~adjH[x2];
                        mk &= (k & 4) ? adjH[x3] : ~adjH[x3];
                        c->Q[k] = mk; if (pc(mk) != ps[k]) ok = 0;
                    }
                    if (!ok) continue;
                    c->roots++;
                    if (!root_ok(c)) continue;
                    c->rootpass++;
                    for (int i = 0; i < n; i++) c->pi[i] = -1;
                    c->pi[v1] = (int8_t)x1; c->pi[v2] = (int8_t)x2; c->pi[v3] = (int8_t)x3;
                    dfs(c, restV, restX, 0);
                }
            }
        }
        nodes += c->nodes; sols += c->sols; roots += c->roots; rootpass += c->rootpass;
        free(c);
    }
    printf("RESULT n=%d T=%d regular=%d exact_guaranteed=%d family=%s blocks=%d anchor_triples=%d roots=%llu root_pass=%llu nodes=%llu solutions_with_repeats=%llu\n",
           n, T, regular, a, fam_ramsey ? "ramsey" : "blocks", nblocks, nt, roots, rootpass, nodes, sols);
    return 0;
}
