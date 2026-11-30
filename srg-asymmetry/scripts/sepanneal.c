/*
 * sepanneal.c -- search for graphs on n vertices in which every pair of vertices is separated
 * by at least t other vertices:  sep(i,j) = |N(i) xor N(j) minus {i,j}| >= t  for all i != j.
 *
 * Seidel form: S = J - I - 2A (0 diagonal, -1 edge, +1 non-edge).  For i != j,
 *     (S^2)_ij = sum_{k != i,j} S_ik S_jk = n - 2 - 2 sep(i,j),
 * so the condition is (S^2)_ij <= b := n - 2 - 2t for every i != j.
 * Flipping S_ab changes only rows a and b of S^2, by delta*S_bk and delta*S_ak (delta = -2 S_ab),
 * and leaves (S^2)_ab and the diagonal unchanged; a move is evaluated in O(n).
 * Energy = sum over pairs of the excess ((S^2)_ij - b)/2 (squared if SQ=1).  Simulated annealing
 * with restarts; every zero-energy graph is printed as n rows of 0/1 (adjacency) after a line
 * "FOUND n t seed".
 *
 * usage: sepanneal n t seed [sweeps] [maxfound] [sq]
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#define MAXN 72
static int n, t, b, SQ;
static int S[MAXN][MAXN], G[MAXN][MAXN];
static uint64_t rs;
static inline uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline double urand(void) { return (rnd() >> 11) * (1.0 / 9007199254740992.0); }
static inline long pen(int x) { if (x <= b) return 0; long e = (x - b) / 2; return SQ ? e * e : e; }
static long energy(void) {
    long E = 0;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) E += pen(G[i][j]);
    return E;
}
static void recompute(void) {
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        int s = 0; for (int k = 0; k < n; k++) s += S[i][k] * S[k][j]; G[i][j] = s;
    }
}
static long delta(int a, int c) {
    int d = -2 * S[a][c]; long dE = 0;
    for (int k = 0; k < n; k++) {
        if (k == a || k == c) continue;
        dE += pen(G[a][k] + d * S[c][k]) - pen(G[a][k]);
        dE += pen(G[c][k] + d * S[a][k]) - pen(G[c][k]);
    }
    return dE;
}
static void flip(int a, int c) {
    int d = -2 * S[a][c];
    for (int k = 0; k < n; k++) {
        if (k == a || k == c) continue;
        G[a][k] += d * S[c][k]; G[k][a] = G[a][k];
        G[c][k] += d * S[a][k]; G[k][c] = G[c][k];
    }
    S[a][c] = -S[a][c]; S[c][a] = S[a][c];
}
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s n t seed [sweeps] [maxfound] [sq]\n", argv[0]); return 1; }
    n = atoi(argv[1]); t = atoi(argv[2]); rs = 0x9E3779B97F4A7C15ULL ^ (uint64_t)atoll(argv[3]) * 0x100000001B3ULL;
    long sweeps = argc > 4 ? atol(argv[4]) : 200000; int maxfound = argc > 5 ? atoi(argv[5]) : 1;
    SQ = argc > 6 ? atoi(argv[6]) : 0;
    b = n - 2 - 2 * t; int found = 0; long restarts = 0;
    for (int i = 0; i < 20; i++) rnd();
    while (found < maxfound) {
        restarts++;
        for (int i = 0; i < n; i++) { S[i][i] = 0; for (int j = i + 1; j < n; j++) { S[i][j] = (rnd() & 1) ? 1 : -1; S[j][i] = S[i][j]; } }
        recompute(); long E = energy(), best = E;
        double T0 = 2.0, T1 = 0.05; long npairs = (long)n * (n - 1) / 2;
        for (long sw = 0; sw < sweeps && E > 0; sw++) {
            double T = T0 * pow(T1 / T0, (double)sw / sweeps);
            for (long m = 0; m < npairs; m++) {
                int a = rnd() % n, c = rnd() % n; if (a == c) continue;
                long dE = delta(a, c);
                if (dE <= 0 || urand() < exp(-dE / T)) { flip(a, c); E += dE; if (E < best) best = E; if (E == 0) break; }
            }
        }
        if (E == 0) {
            found++;
            printf("FOUND %d %d restart %ld\n", n, t, restarts);
            for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) putchar(S[i][j] == -1 ? '1' : '0'); putchar('\n'); }
            fflush(stdout);
        } else if (restarts % 10 == 0) { fprintf(stderr, "restart %ld best %ld\n", restarts, best); }
    }
    return 0;
}
