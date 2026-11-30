/* masksearch.c -- simulated annealing for Seidel matrices S (order n) with (S^2)_ij <= b for all i != j,
 * i.e. every separation >= (n-2-b)/2.  Starts from a given adjacency matrix; only pairs marked 1 in the
 * mask may be flipped.  Energy = sum of squared halved excesses.  Prints every zero-energy matrix found
 * (as adjacency rows) after a FOUND line, then continues (walk) until maxfound.
 * input (stdin): n b ; n rows adjacency ; n rows mask.   usage: masksearch seed steps T0 T1 maxfound
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#define MAXN 72
static int n, b, S[MAXN][MAXN], G[MAXN][MAXN], M[MAXN][MAXN], np_;
static int pa[MAXN * MAXN], pb[MAXN * MAXN];
static uint64_t rs;
static inline uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline double urand(void) { return (rnd() >> 11) * (1.0 / 9007199254740992.0); }
static inline long pen(int x) { if (x <= b) return 0; long e = (x - b) / 2; return e * e; }
static long E;
static long delta(int a, int c) {
    int d = -2 * S[a][c]; long dE = 0;
    for (int k = 0; k < n; k++) {
        if (k == a || k == c) continue;
        dE += pen(G[a][k] + d * S[c][k]) - pen(G[a][k]) + pen(G[c][k] + d * S[a][k]) - pen(G[c][k]);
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
int main(int argc, char **argv) {
    rs = 0x9E3779B97F4A7C15ULL ^ ((uint64_t)atoll(argv[1]) * 0x100000001B3ULL); for (int i = 0; i < 50; i++) rnd();
    long steps = atol(argv[2]); double T0 = atof(argv[3]), T1 = atof(argv[4]); int maxfound = atoi(argv[5]);
    if (scanf("%d %d", &n, &b) != 2) return 1;
    char row[256];
    for (int i = 0; i < n; i++) { scanf("%s", row); for (int j = 0; j < n; j++) S[i][j] = (i == j) ? 0 : (row[j] == '1' ? -1 : 1); }
    for (int i = 0; i < n; i++) { scanf("%s", row); for (int j = 0; j < n; j++) M[i][j] = row[j] == '1'; }
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (M[i][j]) { pa[np_] = i; pb[np_] = j; np_++; }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { int s = 0; for (int k = 0; k < n; k++) s += S[i][k] * S[k][j]; G[i][j] = s; }
    E = 0; for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) E += pen(G[i][j]);
    fprintf(stderr, "start energy %ld, %d flippable pairs\n", E, np_);
    int found = 0; long best = E;
    for (long st = 0; st < steps && found < maxfound; st++) {
        double T = T0 * pow(T1 / T0, (double)(st % 100000000) / (steps < 100000000 ? steps : 100000000));
        int q = rnd() % np_; int a = pa[q], c = pb[q];
        long dE = delta(a, c);
        if (dE <= 0 || urand() < exp(-dE / T)) {
            flip(a, c); E += dE; if (E < best) { best = E; }
            if (E == 0) {
                found++; printf("FOUND step %ld\n", st);
                for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) putchar(S[i][j] == -1 ? '1' : '0'); putchar('\n'); }
                fflush(stdout);
                /* kick: a few random flips to move on */
                for (int r = 0; r < 3; r++) { int q2 = rnd() % np_; long d2 = delta(pa[q2], pb[q2]); flip(pa[q2], pb[q2]); E += d2; }
            }
        }
    }
    fprintf(stderr, "best %ld found %d\n", best, found);
    return 0;
}
