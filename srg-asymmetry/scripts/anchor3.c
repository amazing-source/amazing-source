/*
 * anchor3.c -- independent check of the near-symmetry search, by a different method.
 *
 * mism(pi) = number of vertex pairs {i,j} with A(i,j) != A(pi i, pi j).
 * For a vertex v let delta(v) = #{ w != v : A(v,w) != A(pi v, pi w) }.  Then
 *     sum_v delta(v) = 2 mism(pi).
 * In a k-regular graph delta(v) = |N(v) symdiff pi^-1 N(pi v)| = 2k - 2|N(v) cap pi^-1 N(pi v)|
 * is EVEN.  So if mism(pi) <= T, at most T vertices have delta > 0, and at least n - T
 * vertices have delta = 0: at those "anchors" pi maps neighbours to neighbours exactly.
 *
 * Hence for T <= n - 3 every permutation with mism <= T is exact at three anchors.
 * This program enumerates every anchor triple v1<v2<v3 and every image triple (x1,x2,x3).
 * Exactness at the anchors forces each other vertex w to go to a vertex with the same
 * adjacency pattern to (x1,x2,x3) as w has to (v1,v2,v3); the eight pattern classes must
 * have equal sizes.  The remaining vertices are then assigned by plain depth-first search
 * with the only pruning rule "mismatches so far <= T".
 *
 * No lower bounds, no fixed-point lemma, no shared code with nearsym.c.
 * (For a non-regular graph delta need not be even; the guarantee is then n - 2T anchors.)
 *
 * usage: anchor3 T < graph.txt      (graph.txt: n, then n rows of 0/1)
 * prints every solution (many times over, once per anchor triple); pipe through sort -u.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>

#define MAXN 32
static int n, T;
static uint8_t A[MAXN][MAXN];
static uint32_t adj[MAXN];

typedef struct {
    int order[MAXN], m;
    uint32_t cand[MAXN];
    int8_t pi[MAXN];
    unsigned long long nodes, sols;
} Ctx;

static void dfs(Ctx *c, int d, uint32_t used, int cur) {
    c->nodes++;
    if (d == c->m) {
        int ident = 1;
        for (int i = 0; i < n; i++) if (c->pi[i] != i) { ident = 0; break; }
        if (!ident) {
            c->sols++;
            #pragma omp critical
            {
                printf("SOL mism=%d pi=", cur);
                for (int i = 0; i < n; i++) printf("%d%s", c->pi[i], i + 1 < n ? "," : "\n");
            }
        }
        return;
    }
    int w = c->order[d];
    uint32_t cs = c->cand[w] & ~used;
    while (cs) {
        int y = __builtin_ctz(cs);
        cs &= cs - 1;
        int add = 0;
        for (int e = 0; e < d; e++) {
            int u = c->order[e];
            add += (A[w][u] != A[y][c->pi[u]]);
        }
        if (cur + add <= T) {
            c->pi[w] = (int8_t)y;
            dfs(c, d + 1, used | (1u << y), cur + add);
        }
    }
    c->pi[w] = -1;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s T < graph\n", argv[0]); return 1; }
    T = atoi(argv[1]);
    if (scanf("%d", &n) != 1 || n > MAXN) return 1;
    int deg0 = -1, regular = 1;
    for (int i = 0; i < n; i++) {
        char buf[128];
        if (scanf("%127s", buf) != 1) return 1;
        adj[i] = 0;
        for (int j = 0; j < n; j++) { A[i][j] = buf[j] == '1'; if (A[i][j]) adj[i] |= 1u << j; }
        int d = __builtin_popcount(adj[i]);
        if (deg0 < 0) deg0 = d; else if (d != deg0) regular = 0;
    }
    int anchors_guaranteed = regular ? n - T : n - 2 * T;
    fprintf(stderr, "n=%d T=%d regular=%d: every pi with mism<=T has at least %d exact anchors -> %s\n",
            n, T, regular, anchors_guaranteed, anchors_guaranteed >= 3 ? "enumeration is COMPLETE" : "NOT complete");

    /* list anchor triples */
    int (*tri)[3] = malloc(sizeof(int[3]) * n * n * n);
    int nt = 0;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) for (int c = b + 1; c < n; c++) { tri[nt][0] = a; tri[nt][1] = b; tri[nt][2] = c; nt++; }

    unsigned long long nodes = 0, sols = 0, images = 0;
    #pragma omp parallel for schedule(dynamic, 8) reduction(+:nodes,sols,images)
    for (int t = 0; t < nt; t++) {
        int v1 = tri[t][0], v2 = tri[t][1], v3 = tri[t][2];
        uint32_t all = (n == 32) ? 0xffffffffu : ((1u << n) - 1);
        uint32_t restV = all & ~(1u << v1) & ~(1u << v2) & ~(1u << v3);
        uint32_t P[8]; int ps[8];
        for (int c = 0; c < 8; c++) {
            uint32_t m = restV;
            m &= (c & 1) ? adj[v1] : ~adj[v1];
            m &= (c & 2) ? adj[v2] : ~adj[v2];
            m &= (c & 4) ? adj[v3] : ~adj[v3];
            P[c] = m; ps[c] = __builtin_popcount(m);
        }
        Ctx ctx; ctx.nodes = 0; ctx.sols = 0;
        for (int x1 = 0; x1 < n; x1++) for (int x2 = 0; x2 < n; x2++) {
            if (x2 == x1 || A[x1][x2] != A[v1][v2]) continue;
            for (int x3 = 0; x3 < n; x3++) {
                if (x3 == x1 || x3 == x2 || A[x1][x3] != A[v1][v3] || A[x2][x3] != A[v2][v3]) continue;
                uint32_t restX = all & ~(1u << x1) & ~(1u << x2) & ~(1u << x3);
                uint32_t Q[8]; int ok = 1;
                for (int c = 0; c < 8 && ok; c++) {
                    uint32_t m = restX;
                    m &= (c & 1) ? adj[x1] : ~adj[x1];
                    m &= (c & 2) ? adj[x2] : ~adj[x2];
                    m &= (c & 4) ? adj[x3] : ~adj[x3];
                    Q[c] = m; if (__builtin_popcount(m) != ps[c]) ok = 0;
                }
                if (!ok) continue;
                images++;
                for (int i = 0; i < n; i++) ctx.pi[i] = -1;
                ctx.pi[v1] = (int8_t)x1; ctx.pi[v2] = (int8_t)x2; ctx.pi[v3] = (int8_t)x3;
                /* order: smallest classes first */
                ctx.m = 0;
                int cls[8]; for (int c = 0; c < 8; c++) cls[c] = c;
                for (int i = 0; i < 8; i++) for (int j = i + 1; j < 8; j++) if (ps[cls[j]] < ps[cls[i]]) { int tmp = cls[i]; cls[i] = cls[j]; cls[j] = tmp; }
                for (int i = 0; i < 8; i++) {
                    int c = cls[i]; uint32_t m = P[c];
                    while (m) { int w = __builtin_ctz(m); m &= m - 1; ctx.order[ctx.m++] = w; ctx.cand[w] = Q[c]; }
                }
                dfs(&ctx, 0, 0, 0);
            }
        }
        nodes += ctx.nodes; sols += ctx.sols;
    }
    printf("RESULT n=%d T=%d anchor_triples=%d image_triples_passing=%llu dfs_nodes=%llu solutions_with_repeats=%llu\n",
           n, T, nt, images, nodes, sols);
    return 0;
}
