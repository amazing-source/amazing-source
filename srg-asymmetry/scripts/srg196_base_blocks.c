/* Exhaustive search used in PQ_NONEXISTENCE.md §8.1 item 7: a quasi-symmetric 2-(49,13,13) design with block
   intersections {1,4} and a group G of order 49 regular on points would have base blocks B (|B| = 13) with
   |B cap (B+g)| in {1,4} for every g != 0.  This program counts such B containing 0 and 1 (no loss of generality:
   GL(2,7) is transitive on nonzero vectors of Z7^2; for Z49, B has at least six units, scale one to 1).
   Build: gcc -O2 -o srg196_base_blocks srg196_base_blocks.c
   Run:   ./srg196_base_blocks 0   (G = Z7 x Z7)     ./srg196_base_blocks 1   (G = Z49)
   Expected output: 0 solutions for both (about two minutes each). */
#include <stdio.h>
#include <stdlib.h>
static int SUB[49][49], B[13], D[49], nB = 0;
static long long sols = 0, nodes = 0;
static void dfs(int start) {
  nodes++;
  if (nB == 13) {
    for (int g = 1; g < 49; g++) if (D[g] != 1 && D[g] != 4) return;
    sols++;
    for (int i = 0; i < 13; i++) printf("%d ", B[i]);
    printf("\n");
    return;
  }
  int need = 13 - nB;
  for (int x = start; x <= 49 - need; x++) {
    int ok = 1, i;
    for (i = 0; i < nB; i++) {
      int d1 = SUB[x][B[i]], d2 = SUB[B[i]][x];
      D[d1]++; D[d2]++;
      if (D[d1] > 4 || D[d2] > 4) { ok = 0; i++; break; }
    }
    if (ok) { B[nB++] = x; dfs(x + 1); nB--; }
    for (int j = 0; j < i; j++) { D[SUB[x][B[j]]]--; D[SUB[B[j]][x]]--; }
  }
}
int main(int argc, char **argv) {
  int cyc = argc > 1 ? atoi(argv[1]) : 0;
  for (int a = 0; a < 49; a++) for (int b = 0; b < 49; b++) {
    if (cyc) SUB[a][b] = ((a - b) % 49 + 49) % 49;
    else SUB[a][b] = (((a / 7 - b / 7) % 7 + 7) % 7) * 7 + (((a % 7 - b % 7) % 7 + 7) % 7);
  }
  B[0] = 0; B[1] = 1; nB = 2; D[SUB[1][0]]++; D[SUB[0][1]]++;
  dfs(2);
  fprintf(stderr, "G = %s: %lld base blocks, %lld search nodes\n", cyc ? "Z49" : "Z7 x Z7", sols, nodes);
  return 0;
}
