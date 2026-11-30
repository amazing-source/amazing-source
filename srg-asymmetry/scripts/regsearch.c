/* regsearch.c -- local search for d-regular graphs on n vertices with every separation >= t.
 * Seidel form S = J - I - 2A; condition (S^2)_ij <= b = n-2-2t for all i != j.
 * Moves are edge switches (ab, cd edges; ac, bd non-edges -> ac, bd edges), i.e. four Seidel flips,
 * each updating S^2 in O(n).  Energy = sum_{i<j} excess^2 with excess = ((S^2)_ij - b)/2 > 0.
 * Simulated annealing with restarts.  usage: regsearch n t d seed [steps_per_restart] [maxfound]
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#define MAXN 72
static int n, t, b, d;
static int S[MAXN][MAXN], G[MAXN][MAXN];
static uint64_t rs;
static inline uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline double urand(void) { return (rnd() >> 11) * (1.0 / 9007199254740992.0); }
static inline long pen(int x) { if (x <= b) return 0; long e = (x - b) / 2; return e * e; }
static long E;
static void flip(int a, int c) {   /* flips S_ac and updates G and E */
    int dl = -2 * S[a][c];
    for (int k = 0; k < n; k++) {
        if (k == a || k == c) continue;
        int o1 = G[a][k], n1 = o1 + dl * S[c][k];
        int o2 = G[c][k], n2 = o2 + dl * S[a][k];
        E += pen(n1) - pen(o1) + pen(n2) - pen(o2);
        G[a][k] = G[k][a] = n1; G[c][k] = G[k][c] = n2;
    }
    S[a][c] = S[c][a] = -S[a][c];
}
int main(int argc, char **argv) {
    n = atoi(argv[1]); t = atoi(argv[2]); d = atoi(argv[3]); rs = 0x9E3779B97F4A7C15ULL ^ ((uint64_t)atoll(argv[4]) * 0x100000001B3ULL);
    long steps = argc > 5 ? atol(argv[5]) : 20000000; int maxfound = argc > 6 ? atoi(argv[6]) : 1;
    b = n - 2 - 2 * t; int found = 0; long restart = 0;
    for (int i = 0; i < 50; i++) rnd();
    while (found < maxfound) {
        restart++;
        /* random d-regular graph by a circulant start + many random switches */
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) S[i][j] = (i == j) ? 0 : 1;
        for (int i = 0; i < n; i++) for (int s = 1; s <= d / 2; s++) { int j = (i + s) % n; S[i][j] = S[j][i] = -1; }
        if (d % 2) { for (int i = 0; i < n / 2; i++) { int j = i + n / 2; S[i][j] = S[j][i] = -1; } }
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { int s = 0; for (int k = 0; k < n; k++) s += S[i][k] * S[k][j]; G[i][j] = s; }
        E = 0; for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) E += pen(G[i][j]);
        long best = E; double T0 = 3.0, T1 = 0.02;
        for (long st = 0; st < steps && E > 0; st++) {
            double T = T0 * pow(T1 / T0, (double)st / steps);
            int a = rnd() % n, bb = rnd() % n, c = rnd() % n, dd = rnd() % n;
            if (a == bb || c == dd || a == c || a == dd || bb == c || bb == dd) continue;
            if (S[a][bb] != -1 || S[c][dd] != -1 || S[a][c] != 1 || S[bb][dd] != 1) continue;
            long E0 = E;
            flip(a, bb); flip(c, dd); flip(a, c); flip(bb, dd);
            long dE = E - E0;
            if (dE <= 0 || urand() < exp(-dE / T)) { if (E < best) best = E; }
            else { flip(bb, dd); flip(a, c); flip(c, dd); flip(a, bb); }
        }
        if (E == 0) {
            found++; printf("FOUND n=%d t=%d d=%d restart %ld\n", n, t, d, restart);
            for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) putchar(S[i][j] == -1 ? '1' : '0'); putchar('\n'); }
            fflush(stdout);
        } else fprintf(stderr, "restart %ld best %ld\n", restart, best);
    }
    return 0;
}
