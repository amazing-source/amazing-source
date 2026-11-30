/* kcliques K < matrix : print every clique of size exactly K (vertices 0..n-1, one clique per line).
   Input: first line n, then n lines of n characters '0'/'1'.  n <= 512.  Assumes K is the clique number
   or close to it (prunes with |R| + |P| >= K and a greedy colouring bound). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define W 8
typedef struct { uint64_t w[W]; } bs;
static int n, K, nw; static bs nb[512]; static int R[64]; static long cnt = 0;
static inline int pc(const bs *a) { int c = 0; for (int i = 0; i < nw; i++) c += __builtin_popcountll(a->w[i]); return c; }
static inline int empty(const bs *a) { for (int i = 0; i < nw; i++) if (a->w[i]) return 0; return 1; }
static int colour_bound(const bs *P) {   /* greedy colouring of P: number of colours is an upper bound */
    bs U = *P; int colours = 0;
    while (!empty(&U)) {
        bs Q = U; colours++;
        while (!empty(&Q)) {
            int i = 0; while (!Q.w[i]) i++;
            int v = i * 64 + __builtin_ctzll(Q.w[i]);
            U.w[v >> 6] &= ~(1ULL << (v & 63)); Q.w[v >> 6] &= ~(1ULL << (v & 63));
            for (int j = 0; j < nw; j++) Q.w[j] &= ~nb[v].w[j];
        }
    }
    return colours;
}
static void rec(int r, bs P) {
    if (r == K) { for (int i = 0; i < K; i++) printf(i ? " %d" : "%d", R[i]); printf("\n"); cnt++; return; }
    if (r + pc(&P) < K) return;
    if (r + colour_bound(&P) < K) return;
    while (!empty(&P)) {
        int i = 0; while (!P.w[i]) i++;
        int v = i * 64 + __builtin_ctzll(P.w[i]);
        P.w[v >> 6] &= ~(1ULL << (v & 63));
        bs Q; for (int j = 0; j < nw; j++) Q.w[j] = P.w[j] & nb[v].w[j];
        R[r] = v; rec(r + 1, Q);
        if (r + pc(&P) < K) return;
    }
}
int main(int argc, char **argv) {
    K = atoi(argv[1]); if (scanf("%d", &n) != 1) return 1; nw = (n + 63) / 64;
    char *line = malloc(n + 2);
    for (int i = 0; i < n; i++) { scanf("%s", line); memset(&nb[i], 0, sizeof(bs));
        for (int j = 0; j < n; j++) if (line[j] == '1') nb[i].w[j >> 6] |= 1ULL << (j & 63); }
    bs P; memset(&P, 0, sizeof P); for (int v = 0; v < n; v++) P.w[v >> 6] |= 1ULL << (v & 63);
    rec(0, P); fprintf(stderr, "%ld cliques of size %d\n", cnt, K); return 0;
}
