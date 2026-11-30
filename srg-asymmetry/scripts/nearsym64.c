/*
 * nearsym.c -- exact search for "near-symmetries" of a graph.
 *
 * For a permutation pi of the vertices of G put
 *     mism(pi) = | E(G)  symmetric-difference  pi(E(G)) |
 *              = number of unordered pairs {i,j} with A(i,j) != A(pi i, pi j).
 * To turn pi into an automorphism you must flip at least mism(pi)/2 edges, so
 *     A(G) = Erdos-Renyi degree of asymmetry >= min_{pi != id} mism(pi) / 2 .
 *
 * This program enumerates EVERY permutation pi with
 *     mism(pi) <= T   and   #fixed points of pi <= MAXFIX
 * by branch and bound.  (MAXFIX = n-1 excludes only the identity.)
 *
 * Bound.  With a partial injection assigned, let U = unassigned vertices,
 * X = unused images, m(u,x) = mismatches of u->x against the assigned pairs.
 * Any completion has
 *     mism >= cur + sum_{u in U} [ m(u,pi u) + |deg_U(u) - deg_X(pi u)| / 2 ]
 * (the second term bounds mismatches among still-unassigned pairs; each such
 * pair is seen from both ends, hence the 1/2).  We use the sum of row minima,
 * the sum of column minima, and take the larger.  The fixed-point budget is
 * respected inside the row bound.
 *
 * usage: nearsym T MAXFIX [splitdepth] < graph.txt
 *   graph.txt: n, then n rows of 0/1 characters.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>

#define MAXN 64
#define INF 1000000

static int n, T, MAXFIX;
static uint8_t A[MAXN][MAXN];
static uint64_t adj[MAXN];

typedef struct {
    uint8_t m[MAXN][MAXN];
    int8_t pi[MAXN];
    uint64_t U, X;
    int cur, nfix, depth;
} State;

typedef struct {
    unsigned long long nodes, sols;
    int best;
    int8_t bestpi[MAXN];
} Stats;

static inline int pc(uint64_t x) { return __builtin_popcountll(x); }

/* cost in doubled units of sending u -> x in state s */
static inline int c2(const State *s, int u, int x, const int *dU, const int *dX) {
    int d = dU[u] - dX[x];
    if (d < 0) d = -d;
    return 2 * s->m[u][x] + d;
}

/* Returns lower bound (doubled units) or INF if infeasible; also selects
 * branching vertex *bu and fills cost row for it. */
static int bound_and_select(const State *s, int *bu, int *rowcost) {
    int dU[MAXN], dX[MAXN];
    int off[MAXN], dia[MAXN], r[MAXN];
    int ulist[MAXN], xlist[MAXN], nu = 0, nx = 0;
    for (int v = 0; v < n; v++) {
        if (s->U >> v & 1) { ulist[nu++] = v; dU[v] = pc(adj[v] & s->U); }
        if (s->X >> v & 1) { xlist[nx++] = v; dX[v] = pc(adj[v] & s->X); }
    }
    int slots = MAXFIX - s->nfix;
    /* row minima */
    int colmin[MAXN];
    for (int j = 0; j < nx; j++) colmin[xlist[j]] = INF;
    for (int i = 0; i < nu; i++) {
        int u = ulist[i], o = INF, d = INF;
        for (int j = 0; j < nx; j++) {
            int x = xlist[j];
            int c = c2(s, u, x, dU, dX);
            if (x == u) d = c; else if (c < o) o = c;
            if (c < colmin[x]) colmin[x] = c;
        }
        off[u] = o; dia[u] = d;
    }
    /* apply fixed-point budget: at most `slots` rows may take their diagonal */
    int gains[MAXN], ng = 0;
    long sum = 0;
    for (int i = 0; i < nu; i++) {
        int u = ulist[i];
        if (off[u] >= INF) {             /* only the diagonal is available */
            if (dia[u] >= INF) return INF;
            if (slots <= 0) return INF;
            r[u] = dia[u];
            slots--;                      /* forced fixed point */
            sum += r[u];
            continue;
        }
        r[u] = off[u];
        sum += off[u];
        if (dia[u] < off[u]) gains[ng++] = off[u] - dia[u];
    }
    if (slots < 0) return INF;
    if (ng > 0) {
        if (ng <= slots) { for (int i = 0; i < ng; i++) sum -= gains[i]; }
        else {
            /* subtract the `slots` largest gains */
            for (int t = 0; t < slots; t++) {
                int bi = t;
                for (int i = t + 1; i < ng; i++) if (gains[i] > gains[bi]) bi = i;
                int tmp = gains[t]; gains[t] = gains[bi]; gains[bi] = tmp;
                sum -= gains[t];
            }
        }
    }
    long rowlb = 2L * s->cur + sum;
    long colsum = 0;
    for (int j = 0; j < nx; j++) colsum += colmin[xlist[j]];
    long collb = 2L * s->cur + colsum;
    long lb = rowlb > collb ? rowlb : collb;
    if (lb > 2L * T) return INF;

    /* fail-first: vertex with fewest viable images.  viability test uses the
     * plain (budget-free) relaxation so it is always a valid necessary test. */
    long base = 2L * s->cur;
    long plain = 0; int rmin[MAXN];
    for (int i = 0; i < nu; i++) {
        int u = ulist[i];
        rmin[u] = off[u] < dia[u] ? off[u] : dia[u];
        plain += rmin[u];
    }
    int bestu = -1, bestcnt = INF, bestr = -1;
    int allowdiag = (MAXFIX - s->nfix) > 0;
    for (int i = 0; i < nu; i++) {
        int u = ulist[i], cnt = 0;
        for (int j = 0; j < nx; j++) {
            int x = xlist[j];
            if (x == u && !allowdiag) continue;
            int c = c2(s, u, x, dU, dX);
            if (base + plain - rmin[u] + c <= 2L * T) cnt++;
        }
        if (cnt == 0) return INF;
        if (cnt < bestcnt || (cnt == bestcnt && rmin[u] > bestr)) {
            bestcnt = cnt; bestu = u; bestr = rmin[u];
        }
    }
    *bu = bestu;
    for (int x = 0; x < n; x++) rowcost[x] = INF;
    for (int j = 0; j < nx; j++) {
        int x = xlist[j];
        if (x == bestu && !allowdiag) continue;
        int c = c2(s, bestu, x, dU, dX);
        if (base + plain - rmin[bestu] + c <= 2L * T) rowcost[x] = c;
    }
    return (int)lb;
}

static void assign(const State *s, State *t, int u, int x) {
    memcpy(t, s, sizeof(State));
    t->cur += s->m[u][x];
    t->pi[u] = (int8_t)x;
    t->U &= ~(1ULL << u);
    t->X &= ~(1ULL << x);
    t->nfix += (u == x);
    t->depth++;
    for (int w = 0; w < n; w++) {
        if (!(t->U >> w & 1)) continue;
        uint8_t awu = A[w][u];
        for (int y = 0; y < n; y++) {
            if (!(t->X >> y & 1)) continue;
            t->m[w][y] += (awu != A[y][x]);
        }
    }
}

static void report(const State *s, Stats *st) {
    st->sols++;
    if (s->cur < st->best) { st->best = s->cur; memcpy(st->bestpi, s->pi, sizeof(s->pi)); }
    #pragma omp critical
    {
        printf("SOL mism=%d fixed=%d pi=", s->cur, s->nfix);
        for (int i = 0; i < n; i++) printf("%d%s", s->pi[i], i + 1 < n ? "," : "\n");
        fflush(stdout);
    }
}

static void search(const State *s, Stats *st) {
    st->nodes++;
    if (s->U == 0) {
        if (s->cur <= T && s->nfix <= MAXFIX) report(s, st);
        return;
    }
    int u, rowcost[MAXN];
    if (bound_and_select(s, &u, rowcost) >= INF) return;
    State t;
    /* try images in increasing cost */
    for (;;) {
        int bx = -1, bc = INF;
        for (int x = 0; x < n; x++) if (rowcost[x] < bc) { bc = rowcost[x]; bx = x; }
        if (bx < 0) break;
        rowcost[bx] = INF;
        assign(s, &t, u, bx);
        search(&t, st);
    }
}

/* collect frontier at given depth for parallel execution */
static State *frontier; static size_t nfront, capfront;
static void collect(const State *s, int depth, Stats *st) {
    st->nodes++;
    if (s->U == 0) { if (s->cur <= T && s->nfix <= MAXFIX) report(s, st); return; }
    if (s->depth >= depth) {
        if (nfront == capfront) { capfront = capfront ? 2 * capfront : 1024; frontier = realloc(frontier, capfront * sizeof(State)); }
        frontier[nfront++] = *s;
        return;
    }
    int u, rowcost[MAXN];
    if (bound_and_select(s, &u, rowcost) >= INF) return;
    State t;
    for (int x = 0; x < n; x++) if (rowcost[x] < INF) { assign(s, &t, u, x); collect(&t, depth, st); }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s T MAXFIX [splitdepth] < graph\n", argv[0]); return 1; }
    T = atoi(argv[1]); MAXFIX = atoi(argv[2]);
    int split = argc > 3 ? atoi(argv[3]) : 3;
    if (scanf("%d", &n) != 1 || n > MAXN) return 1;
    for (int i = 0; i < n; i++) {
        char buf[256]; if (scanf("%255s", buf) != 1) return 1;
        adj[i] = 0;
        for (int j = 0; j < n; j++) { A[i][j] = buf[j] == '1'; if (A[i][j]) adj[i] |= 1ULL << j; }
    }
    State s0; memset(&s0, 0, sizeof s0);
    for (int i = 0; i < n; i++) s0.pi[i] = -1;
    s0.U = s0.X = (n == 64) ? ~0ULL : ((1ULL << n) - 1);
    Stats tot = {0, 0, INF, {0}};
    collect(&s0, split, &tot);
    fprintf(stderr, "frontier: %zu subproblems at depth %d\n", nfront, split);
    unsigned long long nodes = tot.nodes, sols = tot.sols; int best = tot.best;
    size_t done = 0;
    #pragma omp parallel
    {
        Stats st = {0, 0, INF, {0}};
        #pragma omp for schedule(dynamic, 1) nowait
        for (size_t i = 0; i < nfront; i++) {
            search(&frontier[i], &st);
            #pragma omp atomic
            done++;
            if ((done & 1023) == 0) {
                #pragma omp critical
                { fprintf(stderr, "  progress %zu / %zu\n", done, nfront); }
            }
        }
        #pragma omp critical
        { nodes += st.nodes; sols += st.sols; if (st.best < best) best = st.best; }
    }
    printf("RESULT n=%d T=%d MAXFIX=%d solutions=%llu min_mism=%d nodes=%llu\n",
           n, T, MAXFIX, sols, best >= INF ? -1 : best, nodes);
    return 0;
}
