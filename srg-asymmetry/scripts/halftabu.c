/* halftabu.c -- tabu search for the "half" of a doubled graph.
 * Find a Seidel matrix X of odd order q with (X^2)_ij + X_ij <= 0 for all i != j, i.e. a graph P
 * on q vertices in which adjacent pairs are separated by >= (q-3)/2 vertices and non-adjacent pairs
 * by >= (q-1)/2.  Then S = [[X, X+I],[X+I, -X]] satisfies S^2 = diag(2X^2+2X+I, 2X^2+2X+I), so the
 * graph of S on 2q vertices has every separation >= q-1 = n/2-1 (the ceiling for n = 2 mod 4).
 * Energy = sum over pairs of the excess of (X^2)_ij + X_ij above 0 (halved), linear + quadratic.
 * usage: halftabu q seed maxsteps maxfound [maxstale]  -> FOUND blocks with the adjacency of P
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#define MAXN 72
static int n, X[MAXN][MAXN], G[MAXN][MAXN];
static long tabu[MAXN][MAXN];
static uint64_t rs;
static inline uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline long pen(int v) { if (v <= 0) return 0; long e = (v + 1) / 2; return 4 * e + e * e; }
/* value of pair (i,j) is G[i][j] + X[i][j] */
static long delta(int a, int c) {
    int d = -2 * X[a][c]; long dE = 0;
    for (int k = 0; k < n; k++) {
        if (k == a || k == c) continue;
        dE += pen(G[a][k] + d * X[c][k] + X[a][k]) - pen(G[a][k] + X[a][k]);
        dE += pen(G[c][k] + d * X[a][k] + X[c][k]) - pen(G[c][k] + X[c][k]);
    }
    dE += pen(G[a][c] - X[a][c]) - pen(G[a][c] + X[a][c]);     /* the pair itself: X_ac changes sign */
    return dE;
}
static void flip(int a, int c) {
    int d = -2 * X[a][c];
    for (int k = 0; k < n; k++) {
        if (k == a || k == c) continue;
        G[a][k] += d * X[c][k]; G[k][a] = G[a][k]; G[c][k] += d * X[a][k]; G[k][c] = G[c][k];
    }
    X[a][c] = X[c][a] = -X[a][c];
}
static long energy(void) { long E = 0; for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) E += pen(G[i][j] + X[i][j]); return E; }
static void randomize(void) {
    for (int i = 0; i < n; i++) { X[i][i] = 0; for (int j = i + 1; j < n; j++) X[i][j] = X[j][i] = (rnd() & 1) ? 1 : -1; }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { int s = 0; for (int k = 0; k < n; k++) s += X[i][k] * X[k][j]; G[i][j] = s; }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) tabu[i][j] = 0;
}
int main(int argc, char **argv) {
    n = atoi(argv[1]); rs = 0x9E3779B97F4A7C15ULL ^ ((uint64_t)atoll(argv[2]) * 0x100000001B3ULL);
    long maxsteps = atol(argv[3]); int maxfound = atoi(argv[4]); long maxstale = argc > 5 ? atol(argv[5]) : 20000;
    for (int i = 0; i < 50; i++) rnd();
    randomize(); long E = energy(), best = E, lastimp = 0; int found = 0; long restarts = 1;
    for (long st = 1; st <= maxsteps && found < maxfound; st++) {
        long bestd = 1L << 60; int ba = -1, bc = -1, ties = 0;
        for (int a = 0; a < n; a++) for (int c = a + 1; c < n; c++) {
            long dE = delta(a, c);
            if (!(tabu[a][c] < st || E + dE < best)) continue;
            if (dE < bestd) { bestd = dE; ba = a; bc = c; ties = 1; }
            else if (dE == bestd && (rnd() % (++ties)) == 0) { ba = a; bc = c; }
        }
        if (ba < 0) continue;
        flip(ba, bc); E += bestd; tabu[ba][bc] = st + 3 + rnd() % (n / 2 + 1);
        if (E < best) { best = E; lastimp = st; }
        if (E == 0) {
            found++; printf("FOUND q=%d step %ld restart %ld\n", n, st, restarts);
            for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) putchar(X[i][j] == -1 ? '1' : '0'); putchar('\n'); }
            fflush(stdout); randomize(); E = energy(); best = E; lastimp = st; restarts++;
        } else if (st - lastimp > maxstale) {
            fprintf(stderr, "restart %ld at step %ld best %ld\n", restarts, st, best);
            randomize(); E = energy(); best = E; lastimp = st; restarts++;
        }
    }
    return 0;
}
