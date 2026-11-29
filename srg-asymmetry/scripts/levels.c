/*
 * levels.c -- the level-4 invariants of a graph, at vertex level and at pair level.
 *
 * For every graph (graph6, one per line on stdin, n <= 64) prints one CSV line
 *
 *   idx,n,kap_vals,kap_min,kap_max,a_vals,b_vals,cl_kappa,cl_kappa_ref,cl_edge,cl_non,cl_full,rounds
 *
 *   eps(x,y)    = number of edges inside N(x) cap N(y)            (pair-level 4-vertex count)
 *   kappa(x)    = number of K4 through x = (1/3) sum_{y~x} eps    (vertex-level 4-vertex count;
 *                 in a strongly regular graph every vertex-rooted 4-vertex count is an affine
 *                 function of kappa(x))
 *   kap_vals    number of distinct values of kappa
 *   a_vals      number of distinct eps on edges,  b_vals on non-edges   (1 and 1 <=> 4-vertex condition)
 *   cl_kappa    number of vertex classes given by kappa alone (= kap_vals)
 *   cl_kappa_ref  classes after colour refinement of the GRAPH started from kappa
 *   cl_edge     classes after refinement with pair colours (adjacency, eps on edges only)
 *   cl_non      ... (adjacency, eps on non-edges only)
 *   cl_full     ... (adjacency, eps)        -- "wl4" of laws.py
 *   rounds      refinement rounds used by cl_full
 *
 * With -v the final cl_full classes and kappa are printed per vertex as well.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXN 64
typedef uint64_t u64;
static int n; static u64 adj[MAXN]; static int eps[MAXN][MAXN]; static int kap[MAXN];

static int read_g6(char *s) {
    int len = strlen(s); while (len && (s[len-1]=='\n'||s[len-1]=='\r')) s[--len]=0;
    if (!len) return 0;
    int pos=1;
    if (s[0]==126) { n = ((s[1]-63)<<12) | ((s[2]-63)<<6) | (s[3]-63); pos=4; } else n = s[0]-63;
    if (n > MAXN || n < 1) { fprintf(stderr,"n out of range\n"); exit(1); }
    memset(adj,0,sizeof adj);
    int bit=0;
    for (int j=1;j<n;j++) for (int i=0;i<j;i++) {
        int v = (s[pos]-63) >> (5-bit) & 1;
        if (v) { adj[i] |= 1ULL<<j; adj[j] |= 1ULL<<i; }
        if (++bit==6) { bit=0; pos++; }
    }
    return 1;
}

static int cmp_u64(const void *a,const void *b){u64 x=*(const u64*)a,y=*(const u64*)b;return x<y?-1:x>y;}

/* colour refinement on vertices; pair colour pc[x][y] (small ints) fixed. returns #classes */
static int refine(int pc[MAXN][MAXN], int *col, int *rounds) {
    int nc = 0; { int seen[MAXN*4]; int m=0; for (int i=0;i<n;i++){int f=0;for(int j=0;j<m;j++)if(seen[j]==col[i])f=1;if(!f)seen[m++]=col[i];} nc=m; }
    int r = 0;
    for (;;) {
        /* signature of x: (col[x], sorted multiset of (pc[x][y], col[y])) hashed exactly via sorting */
        static u64 sig[MAXN][MAXN]; 
        for (int x=0;x<n;x++) {
            int m=0; for (int y=0;y<n;y++) if (y!=x) sig[x][m++] = ((u64)pc[x][y]<<20) | (u64)col[y];
            qsort(sig[x], m, sizeof(u64), cmp_u64);
            sig[x][n-1] = (u64)col[x];
        }
        int newc[MAXN]; int m=0; int rep[MAXN];
        for (int x=0;x<n;x++) {
            int f=-1; for (int j=0;j<m;j++) if (!memcmp(sig[x],sig[rep[j]],n*sizeof(u64))) { f=j; break; }
            if (f<0) { rep[m]=x; f=m++; }
            newc[x]=f;
        }
        r++;
        if (m==nc) { if (rounds) *rounds=r; return m; }
        nc=m; memcpy(col,newc,sizeof(int)*n);
    }
}

int main(int argc,char**argv) {
    int verbose = argc>1 && !strcmp(argv[1],"-v");
    static char line[4096]; int idx=0;
    printf("idx,n,kap_vals,kap_min,kap_max,a_vals,b_vals,cl_kappa,cl_kappa_ref,cl_edge,cl_non,cl_full,rounds\n");
    while (fgets(line,sizeof line,stdin)) {
        if (!read_g6(line)) continue; idx++;
        for (int x=0;x<n;x++) for (int y=x+1;y<n;y++) {
            u64 M = adj[x]&adj[y]; int e=0; u64 t=M;
            while (t) { int z=__builtin_ctzll(t); t&=t-1; e += __builtin_popcountll(adj[z]&M); }
            eps[x][y]=eps[y][x]=e/2;
        }
        int kmin=1<<30,kmax=-1;
        for (int x=0;x<n;x++) { int s=0; for (int y=0;y<n;y++) if (adj[x]>>y&1) s+=eps[x][y]; kap[x]=s/3; if(kap[x]<kmin)kmin=kap[x]; if(kap[x]>kmax)kmax=kap[x]; }
        /* distinct values */
        int av[4096],na=0,bv[4096],nb=0,kv[MAXN],nk=0;
        for (int x=0;x<n;x++) { int f=0; for(int j=0;j<nk;j++) if(kv[j]==kap[x]) f=1; if(!f) kv[nk++]=kap[x];
          for (int y=x+1;y<n;y++) { int e=eps[x][y];
            if (adj[x]>>y&1) { int g=0; for(int j=0;j<na;j++) if(av[j]==e) g=1; if(!g) av[na++]=e; }
            else { int g=0; for(int j=0;j<nb;j++) if(bv[j]==e) g=1; if(!g) bv[nb++]=e; } } }
        static int pc[MAXN][MAXN]; int col[MAXN]; int rounds=0;
        /* refinement of the graph from kappa */
        for (int x=0;x<n;x++) for (int y=0;y<n;y++) pc[x][y] = (adj[x]>>y&1);
        for (int x=0;x<n;x++) col[x]=kap[x];
        int ckr = refine(pc,col,NULL);
        /* edges only */
        for (int x=0;x<n;x++) for (int y=0;y<n;y++) pc[x][y] = (adj[x]>>y&1) ? 1+eps[x][y] : 0;
        for (int x=0;x<n;x++) col[x]=0;
        int ce = refine(pc,col,NULL);
        for (int x=0;x<n;x++) for (int y=0;y<n;y++) pc[x][y] = (adj[x]>>y&1) ? 0 : 1+eps[x][y];
        for (int x=0;x<n;x++) col[x]=0;
        int cn = refine(pc,col,NULL);
        for (int x=0;x<n;x++) for (int y=0;y<n;y++) pc[x][y] = ((adj[x]>>y&1)<<16) | eps[x][y];
        for (int x=0;x<n;x++) col[x]=0;
        int cf = refine(pc,col,&rounds);
        printf("%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",idx,n,nk,kmin,kmax,na,nb,nk,ckr,ce,cn,cf,rounds);
        if (verbose) { printf("  kappa:"); for(int x=0;x<n;x++) printf(" %d",kap[x]); printf("\n  class:"); for(int x=0;x<n;x++) printf(" %d",col[x]); printf("\n"); }
    }
    return 0;
}
