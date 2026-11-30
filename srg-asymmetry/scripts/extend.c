/* extend.c -- exhaustive one-vertex extension preserving a separation bound.
 * Input: graph6 graphs on n vertices with minimum separation >= t-1.  Output: every graph on n+1
 * vertices (graph6, NOT canonical; pipe through nauty-labelg | sort -u) obtained by adding a vertex v
 * such that the new graph has minimum separation >= t.
 * Completeness: if G' on n+1 vertices has min sep >= t, then G' - v has min sep >= t-1 for every v,
 * so G' is produced from any listed representative of the isomorphism class of G' - v.
 * Speed: an old pair (i,j) with sep = t-1 must be distinguished by v, i.e. v is adjacent to exactly
 * one of i, j.  So N(v) is a union of colour classes of the "tight graph" (which must be bipartite);
 * the remaining freedom is enumerated directly, and the new pairs (v,i) are checked at the end.
 * usage: extend t < in.g6 > out.g6
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int n, t;
static uint64_t adj[64];
static void put_g6(int m, uint64_t *a) {
    char buf[1024]; int p = 0; buf[p++] = (char)(m + 63);
    int bit = 0, val = 0;
    for (int j = 1; j < m; j++) for (int i = 0; i < j; i++) {
        val = (val << 1) | (int)((a[i] >> j) & 1); bit++;
        if (bit == 6) { buf[p++] = (char)(val + 63); bit = 0; val = 0; }
    }
    if (bit) { val <<= (6 - bit); buf[p++] = (char)(val + 63); }
    buf[p++] = '\n'; buf[p] = 0; fputs(buf, stdout);
}
int main(int argc, char **argv) {
    t = atoi(argv[1]); char line[4096]; long in = 0, out = 0;
    while (fgets(line, sizeof line, stdin)) {
        char *p = line; if (*p == '>') continue;
        n = *p++ - 63; memset(adj, 0, sizeof adj);
        int bit = 0, val = 0;
        for (int j = 1; j < n; j++) for (int i = 0; i < j; i++) {
            if (bit == 0) { val = *p++ - 63; bit = 6; }
            bit--; if ((val >> bit) & 1) { adj[i] |= 1ULL << j; adj[j] |= 1ULL << i; }
        }
        in++;
        /* tight graph: pairs with sep = t-1 must be separated by v */
        uint64_t tight[64]; memset(tight, 0, sizeof tight); int bad = 0;
        for (int i = 0; i < n && !bad; i++) for (int j = i + 1; j < n; j++) {
            int s = __builtin_popcountll((adj[i] ^ adj[j]) & ~((1ULL << i) | (1ULL << j)));
            if (s < t - 1) { bad = 1; break; }
            if (s == t - 1) { tight[i] |= 1ULL << j; tight[j] |= 1ULL << i; }
        }
        if (bad) continue;
        /* 2-colour each component of the tight graph */
        int col[64], comp[64], nc = 0; for (int i = 0; i < n; i++) col[i] = -1;
        for (int s = 0; s < n && !bad; s++) {
            if (col[s] >= 0) continue;
            int stack[64], sp = 0; stack[sp++] = s; col[s] = 0; comp[s] = nc;
            while (sp && !bad) {
                int x = stack[--sp];
                for (uint64_t r = tight[x]; r; r &= r - 1) {
                    int y = __builtin_ctzll(r);
                    if (col[y] < 0) { col[y] = col[x] ^ 1; comp[y] = nc; stack[sp++] = y; }
                    else if (col[y] == col[x]) { bad = 1; break; }
                }
            }
            nc++;
        }
        if (bad || nc > 30) { if (nc > 30) fprintf(stderr, "too many components (%d), skipped\n", nc); continue; }
        uint64_t cls[64]; memset(cls, 0, sizeof cls);           /* colour-0 class of each component */
        uint64_t whole[64]; memset(whole, 0, sizeof whole);
        for (int i = 0; i < n; i++) { whole[comp[i]] |= 1ULL << i; if (col[i] == 0) cls[comp[i]] |= 1ULL << i; }
        for (uint64_t mask = 0; mask < (1ULL << nc); mask++) {
            uint64_t N = 0;
            for (int c = 0; c < nc; c++) N |= ((mask >> c) & 1) ? cls[c] : (whole[c] & ~cls[c]);
            /* new pairs (v,i): sep = |N(v) xor N(i)| minus {v,i}; N(v) = N, N(i) includes v iff i in N */
            int ok = 1;
            for (int i = 0; i < n; i++) {
                int s = __builtin_popcountll((N ^ adj[i]) & ~(1ULL << i));
                if (s < t) { ok = 0; break; }
            }
            if (!ok) continue;
            uint64_t a2[64]; for (int i = 0; i < n; i++) a2[i] = adj[i] | (((N >> i) & 1) ? (1ULL << n) : 0);
            a2[n] = N; put_g6(n + 1, a2); out++;
        }
    }
    fprintf(stderr, "input %ld graphs, output %ld extensions\n", in, out);
    return 0;
}
