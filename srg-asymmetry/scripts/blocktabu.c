/* septabu.c -- tabu search for Seidel matrices of order n with (S^2)_ij <= b for all i != j
 * (every separation >= (n-2-b)/2).  Each step evaluates all C(n,2) single flips exactly (O(n^3)),
 * takes the best non-tabu one (aspiration if it beats the best energy), and forbids re-flipping that
 * pair for a random tenure.  Energy = sum of halved excesses (linear) plus a small quadratic term.
 * Restart after maxstale steps without improvement.  Every solution is printed (adjacency rows).
 * usage: septabu n b seed maxsteps maxfound [maxstale]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#define MAXN 72
static int n, b, S[MAXN][MAXN], G[MAXN][MAXN], blk[MAXN];
static long tabu[MAXN][MAXN];
static uint64_t rs;
static inline uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline long penw(int x) { if (x <= b) return 0; long e = (x - b) / 2; return 4 * e + e * e; }
static inline long penc(int x) { long e = (x < 0 ? -x : x) / 2; return 4 * e + e * e; }
#define PEN(i,j,x) (blk[i]==blk[j] ? penw(x) : penc(x))
static long delta(int a, int c) {
    int d = -2 * S[a][c]; long dE = 0;
    for (int k = 0; k < n; k++) {
        if (k == a || k == c) continue;
        dE += PEN(a,k,G[a][k] + d * S[c][k]) - PEN(a,k,G[a][k]) + PEN(c,k,G[c][k] + d * S[a][k]) - PEN(c,k,G[c][k]);
    }
    return dE;
}
static void flip(int a, int c) {
    int d = -2 * S[a][c];
    for (int k = 0; k < n; k++) {
        if (k == a || k == c) continue;
        G[a][k] += d * S[c][k]; G[k][a] = G[a][k]; G[c][k] += d * S[a][k]; G[k][c] = G[c][k];
    }
    S[a][c] = S[c][a] = -S[a][c];
}
static long energy(void) { long E = 0; for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) E += PEN(i,j,G[i][j]); return E; }
static void randomize(void) {
    for (int i = 0; i < n; i++) { S[i][i] = 0; for (int j = i + 1; j < n; j++) S[i][j] = S[j][i] = (rnd() & 1) ? 1 : -1; }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { int s = 0; for (int k = 0; k < n; k++) s += S[i][k] * S[k][j]; G[i][j] = s; }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) tabu[i][j] = 0;
}
int main(int argc, char **argv) {
    n = atoi(argv[1]); b = atoi(argv[2]); rs = 0x9E3779B97F4A7C15ULL ^ ((uint64_t)atoll(argv[3]) * 0x100000001B3ULL);
    long maxsteps = atol(argv[4]); int maxfound = atoi(argv[5]); long maxstale = argc > 6 ? atol(argv[6]) : 20000; int asz = argc > 7 ? atoi(argv[7]) : n; for (int i = 0; i < n; i++) blk[i] = i >= asz;
    for (int i = 0; i < 50; i++) rnd();
    randomize(); long E = energy(), best = E, lastimp = 0; int found = 0; long restarts = 1;
    for (long st = 1; st <= maxsteps && found < maxfound; st++) {
        long bestd = 1L << 60; int ba = -1, bc = -1, ties = 0;
        for (int a = 0; a < n; a++) for (int c = a + 1; c < n; c++) {
            long dE = delta(a, c);
            int ok = tabu[a][c] < st || E + dE < best;
            if (!ok) continue;
            if (dE < bestd) { bestd = dE; ba = a; bc = c; ties = 1; }
            else if (dE == bestd && (rnd() % (++ties)) == 0) { ba = a; bc = c; }
        }
        if (ba < 0) continue;
        flip(ba, bc); E += bestd; tabu[ba][bc] = st + 5 + rnd() % (n / 2 + 1);
        if (E < best) { best = E; lastimp = st; }
        if (E == 0) {
            found++; printf("FOUND n=%d b=%d step %ld restart %ld\n", n, b, st, restarts);
            for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) putchar(S[i][j] == -1 ? '1' : '0'); putchar('\n'); }
            fflush(stdout);
            randomize(); E = energy(); best = E; lastimp = st; restarts++;
        } else if (st - lastimp > maxstale) {
            fprintf(stderr, "restart %ld at step %ld, best %ld\n", restarts, st, best);
            randomize(); E = energy(); best = E; lastimp = st; restarts++;
        }
    }
    return 0;
}
