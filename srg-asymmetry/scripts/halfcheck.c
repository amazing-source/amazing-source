/* minsep.c -- read graph6 graphs (n <= 64) on stdin; print those whose minimum separation
 * min_{i<j} |N(i) xor N(j) minus {i,j}| is >= t, followed by the separation profile.
 * usage: minsep t [quiet]   (quiet: only print counts) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int main(int argc, char **argv) {
    int t = atoi(argv[1]), quiet = argc > 2;
    char line[4096]; long tot = 0, hit = 0;
    while (fgets(line, sizeof line, stdin)) {
        char *p = line; if (*p == '>') continue;
        int n = *p++ - 63; uint64_t adj[64]; memset(adj, 0, sizeof adj);
        int bit = 0, val = 0, k = 0;
        for (int j = 1; j < n; j++) for (int i = 0; i < j; i++) {
            if (bit == 0) { val = *p++ - 63; bit = 6; }
            bit--; if ((val >> bit) & 1) { adj[i] |= 1ULL << j; adj[j] |= 1ULL << i; }
        }
        tot++; int mn = 1000, mx = 0;
        for (int i = 0; i < n && mn >= 0; i++) for (int j = i + 1; j < n; j++) {
            uint64_t d = (adj[i] ^ adj[j]) & ~((1ULL << i) | (1ULL << j));
            int s = __builtin_popcountll(d); int need = ((adj[i] >> j) & 1) ? (n - 3) / 2 : (n - 1) / 2; if (s - need < mn) mn = s - need; if (s > mx) mx = s;
            if (mn < 0) break;
        }
        if (mn >= 0) { hit++; if (!quiet) { line[strcspn(line, "\n")] = 0; printf("%s minsep %d maxsep %d\n", line, mn, mx); } }
        (void)k;
    }
    fprintf(stderr, "total %ld  with minsep >= %d: %ld\n", tot, t, hit);
    return 0;
}
