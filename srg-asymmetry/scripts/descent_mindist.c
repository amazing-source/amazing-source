/* Exact minimum distance of a linear code over F_7 (Brouwer-Zimmermann with disjoint information sets).
 *
 * Input (stdin): "k n stop_at" and then k rows of n entries in 0..6 (a generator matrix of full rank k, n <= 64).
 * The program finds m disjoint information sets I_1..I_m (systematic generator matrices G_j), and for w = 1, 2, ...
 * and j = 1..m enumerates every codeword whose restriction to I_j has weight exactly w (projectively: the first
 * nonzero coordinate of the message is 1).  A codeword not yet seen has weight >= w + 1 on I_1..I_j and >= w on
 * the other sets, so after (w, j) every unseen codeword has weight >= m w + j.  It stops when the lightest word seen
 * has weight <= that bound (that weight is then the minimum distance), or when a word of weight <= stop_at is seen.
 * Output, last line: "lower=<bound> found=<weight> sets=<m> levels=<w>".
 *
 * Used by descent_long.py --full (DESCENT.md Lemma 24.3).  Compile: cc -O3 -march=native descent_mindist.c
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NMAX 64
#define KMAX 32

static int K, N, STOP;
static uint8_t G0[KMAX][NMAX];
static uint8_t SYS[4][KMAX][NMAX];          /* systematic generators */
static uint8_t MUL[4][KMAX][7][NMAX] __attribute__((aligned(64)));
static int best = 1 << 30;
static uint8_t bestword[NMAX];
static long long leaves = 0;

static int inv7(int a) { static const int t[7] = {0, 1, 4, 5, 2, 3, 6}; return t[a % 7]; }

static uint64_t rng_state = 88172645463325252ULL;
static uint64_t rnd(void) { rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17; return rng_state; }

/* row-reduce a copy of G0 choosing pivots only in columns allowed[] (in the given order); returns the number of
 * pivots found and writes the pivot columns to piv[] and the reduced matrix to out */
static int reduce(const int *order, int norder, uint8_t out[KMAX][NMAX], int *piv) {
    uint8_t A[KMAX][NMAX];
    memcpy(A, G0, sizeof(A));
    int r = 0;
    for (int t = 0; t < norder && r < K; t++) {
        int c = order[t], p = -1;
        for (int i = r; i < K; i++) if (A[i][c]) { p = i; break; }
        if (p < 0) continue;
        if (p != r) for (int j = 0; j < N; j++) { uint8_t x = A[p][j]; A[p][j] = A[r][j]; A[r][j] = x; }
        int iv = inv7(A[r][c]);
        for (int j = 0; j < N; j++) A[r][j] = (uint8_t)((A[r][j] * iv) % 7);
        for (int i = 0; i < K; i++) if (i != r && A[i][c]) {
            int f = A[i][c];
            for (int j = 0; j < N; j++) A[i][j] = (uint8_t)((A[i][j] + 7 * 7 - f * A[r][j]) % 7);
        }
        piv[r++] = c;
    }
    memcpy(out, A, sizeof(A));
    return r;
}

static inline void addv(uint8_t *dst, const uint8_t *a, const uint8_t *b) {
    for (int j = 0; j < NMAX; j++) { uint8_t s = (uint8_t)(a[j] + b[j]); dst[j] = s >= 7 ? (uint8_t)(s - 7) : s; }
}

static inline int weight(const uint8_t *c) {
    int w = 0;
    for (int j = 0; j < NMAX; j++) w += c[j] != 0;
    return w;
}

static int SET;
static uint8_t stackv[KMAX + 1][NMAX] __attribute__((aligned(64)));

/* choose 'left' more positions > last, current partial sum at depth d */
static void rec(int d, int last, int left) {
    if (left == 0) {
        int w = weight(stackv[d]);
        leaves++;
        if (w < best) { best = w; memcpy(bestword, stackv[d], NMAX); }
        return;
    }
    for (int i = last + 1; i <= K - left; i++) {
        int a0 = (d == 0) ? 1 : 1, a1 = (d == 0) ? 1 : 6;      /* projective: first coefficient 1 */
        for (int a = a0; a <= a1; a++) {
            addv(stackv[d + 1], stackv[d], MUL[SET][i][a]);
            rec(d + 1, i, left - 1);
            if (best <= STOP) return;
        }
    }
}

int main(void) {
    if (scanf("%d %d %d", &K, &N, &STOP) != 3 || K > KMAX || N > NMAX) { fprintf(stderr, "bad input\n"); return 2; }
    for (int i = 0; i < K; i++) for (int j = 0; j < N; j++) { int x; if (scanf("%d", &x) != 1) return 2; G0[i][j] = (uint8_t)(((x % 7) + 7) % 7); }
    /* find as many disjoint information sets as possible (random column orders) */
    int bestm = 0, bestpiv[4][KMAX];
    uint8_t bestsys[4][KMAX][NMAX];
    for (int attempt = 0; attempt < 2000 && bestm < N / K; attempt++) {
        int used[NMAX] = {0}, m = 0, piv[4][KMAX];
        uint8_t sys[4][KMAX][NMAX];
        for (int j = 0; j < 4 && m < 4; j++) {
            int order[NMAX], no = 0;
            for (int c = 0; c < N; c++) if (!used[c]) order[no++] = c;
            for (int t = no - 1; t > 0; t--) { int s = (int)(rnd() % (uint64_t)(t + 1)); int x = order[t]; order[t] = order[s]; order[s] = x; }
            int r = reduce(order, no, sys[m], piv[m]);
            if (r < K) break;
            for (int t = 0; t < K; t++) used[piv[m][t]] = 1;
            m++;
        }
        if (m > bestm) { bestm = m; memcpy(bestpiv, piv, sizeof(piv)); memcpy(bestsys, sys, sizeof(sys)); }
    }
    if (bestm == 0) { fprintf(stderr, "generator matrix is not of full rank\n"); return 2; }
    int m = bestm;
    memcpy(SYS, bestsys, sizeof(SYS));
    for (int s = 0; s < m; s++)
        for (int i = 0; i < K; i++)
            for (int a = 0; a < 7; a++)
                for (int j = 0; j < NMAX; j++) MUL[s][i][a][j] = (uint8_t)(j < N ? (a * SYS[s][i][j]) % 7 : 0);
    memset(stackv[0], 0, NMAX);
    int lower = 0, w;
    for (w = 1; w <= K; w++) {
        for (int s = 0; s < m; s++) {
            SET = s;
            rec(0, -1, w);
            lower = m * w + (s + 1);
            fprintf(stderr, "level %d set %d: lightest %d, unseen words have weight >= %d (%lld words)\n", w, s + 1, best, lower, leaves);
            if (best <= lower || best <= STOP) goto done;
        }
    }
done:
    printf("word:");
    for (int j = 0; j < N; j++) printf(" %d", bestword[j]);
    printf("\nlower=%d found=%d sets=%d levels=%d\n", lower, best, m, w);
    return 0;
}
