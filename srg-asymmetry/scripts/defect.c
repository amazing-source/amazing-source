/*
 * defect.c -- size of the 4-vertex defect of a graph, and 2-ranks.
 *
 * eps(x,y) = number of edges inside N(x) cap N(y).  For every graph (graph6 on stdin, n <= 64):
 *
 *   idx,n,edges,k4,sa,sa2,sb,sb2,sk,sk2,rank2_A,rank2_AI
 *
 *   k4          number of K4 in the graph
 *   sa, sa2     sum and sum of squares of eps over edges
 *   sb, sb2     the same over non-edges
 *   sk, sk2     sum and sum of squares of kappa(x) = number of K4 through x
 *   rank2_A     rank of A over GF(2);  rank2_AI  rank of A + I over GF(2)
 *
 * The 4-vertex condition holds iff both variances vanish; the vertex-rooted 4-vertex counts are
 * constant iff the variance of kappa vanishes.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXN 64
typedef uint64_t u64;
static int n; static u64 adj[MAXN];
static int read_g6(char *s) {
    int len = strlen(s); while (len && (s[len-1]=='\n'||s[len-1]=='\r')) s[--len]=0;
    if (!len) return 0;
    int pos=1;
    if (s[0]==126) { n = ((s[1]-63)<<12) | ((s[2]-63)<<6) | (s[3]-63); pos=4; } else n = s[0]-63;
    if (n > MAXN || n < 1) { fprintf(stderr,"n out of range\n"); exit(1); }
    memset(adj,0,sizeof adj); int bit=0;
    for (int j=1;j<n;j++) for (int i=0;i<j;i++) {
        int v = (s[pos]-63) >> (5-bit) & 1;
        if (v) { adj[i] |= 1ULL<<j; adj[j] |= 1ULL<<i; }
        if (++bit==6) { bit=0; pos++; }
    }
    return 1;
}
static int rank2(u64 *rows0) {
    u64 r[MAXN]; memcpy(r,rows0,sizeof(u64)*n); int rank=0;
    for (int c=0;c<n;c++) { int p=-1; for (int i=rank;i<n;i++) if (r[i]>>c&1) { p=i; break; }
        if (p<0) continue; u64 t=r[p]; r[p]=r[rank]; r[rank]=t;
        for (int i=0;i<n;i++) if (i!=rank && (r[i]>>c&1)) r[i]^=r[rank];
        rank++; }
    return rank;
}
int main(void) {
    static char line[4096]; int idx=0;
    printf("idx,n,edges,k4,sa,sa2,sb,sb2,sk,sk2,rank2_A,rank2_AI\n");
    while (fgets(line,sizeof line,stdin)) {
        if (!read_g6(line)) continue; idx++;
        long sa=0,sa2=0,sb=0,sb2=0,ne=0; long kap[MAXN]; memset(kap,0,sizeof kap);
        for (int x=0;x<n;x++) for (int y=x+1;y<n;y++) {
            u64 M = adj[x]&adj[y]; int e=0; u64 t=M;
            while (t) { int z=__builtin_ctzll(t); t&=t-1; e += __builtin_popcountll(adj[z]&M); }
            e/=2;
            if (adj[x]>>y&1) { sa+=e; sa2+=(long)e*e; ne++; kap[x]+=e; kap[y]+=e; } else { sb+=e; sb2+=(long)e*e; }
        }
        long sk=0,sk2=0; for (int x=0;x<n;x++) { kap[x]/=3; sk+=kap[x]; sk2+=kap[x]*kap[x]; }
        u64 ai[MAXN]; for (int i=0;i<n;i++) ai[i]=adj[i]|(1ULL<<i);
        printf("%d,%d,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%d,%d\n",idx,n,ne,sa/6,sa,sa2,sb,sb2,sk,sk2,rank2(adj),rank2(ai));
    }
    return 0;
}
