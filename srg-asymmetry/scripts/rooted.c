/*
 * rooted.c -- vertex-rooted induced subgraph counts.
 *
 *   rooted T [-v] < graphs.g6          (T = 4, 5 or 6;  n <= 64)
 *
 * For every vertex x the vector V_T(x): for each isomorphism type of a T-vertex graph with a
 * distinguished vertex, the number of T-subsets containing x that induce it with x as the
 * distinguished vertex.  Two vertices in one orbit of Aut(G) have equal vectors; V_n is the
 * pointed isomorphism type.  Output, one line per graph:
 *
 *   idx,n,T,classes,hash          classes = number of distinct vectors among the vertices
 *
 * -v prints the class of every vertex.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXN 64
typedef uint64_t u64;
static int n; static unsigned char a[MAXN][MAXN];
static int T, m, nb;                 /* m = T-1 other vertices, nb = number of code bits */
static int *canon, ntypes; static int pairpos[5][5];

static int read_g6(char *s) {
    int len = strlen(s); while (len && (s[len-1]=='\n'||s[len-1]=='\r')) s[--len]=0;
    if (!len) return 0;
    int pos=1;
    if (s[0]==126) { n = ((s[1]-63)<<12) | ((s[2]-63)<<6) | (s[3]-63); pos=4; } else n = s[0]-63;
    if (n > MAXN || n < 1) { fprintf(stderr,"n out of range\n"); exit(1); }
    memset(a,0,sizeof a); int bit=0;
    for (int j=1;j<n;j++) for (int i=0;i<j;i++) {
        int v = (s[pos]-63) >> (5-bit) & 1; a[i][j]=a[j][i]=v;
        if (++bit==6) { bit=0; pos++; }
    }
    return 1;
}
/* code: bits 0..m-1 = root adjacency of vertex i; then pair bits (i<j) at position m + pairpos[i][j] */
static void build_canon(void) {
    int p=0; for (int j=1;j<m;j++) for (int i=0;i<j;i++) { pairpos[i][j]=pairpos[j][i]=p++; }
    nb = m + p; int size = 1<<nb; canon = malloc(sizeof(int)*size); int *rep = malloc(sizeof(int)*size);
    for (int c=0;c<size;c++) rep[c]=-1;
    int perm[5]; int nperm=0; static int perms[120][5];
    int idx[5]={0,1,2,3,4};
    /* generate permutations of m elements */
    int used[5]={0}; int stack[5]; int depth=0; (void)idx; (void)perm; (void)stack; (void)depth;
    /* simple recursive generation via iteration over base-m numbers */
    int tot=1; for (int i=0;i<m;i++) tot*=m;
    for (int x=0;x<tot;x++) { int y=x; int ok=1; memset(used,0,sizeof used); int pp[5];
        for (int i=0;i<m;i++) { pp[i]=y%m; y/=m; if (used[pp[i]]) ok=0; used[pp[i]]=1; }
        if (ok) { memcpy(perms[nperm++],pp,sizeof pp); } }
    ntypes=0;
    for (int c=0;c<size;c++) {
        if (rep[c]>=0) continue;
        for (int q=0;q<nperm;q++) { int *pp=perms[q]; int d=0;
            for (int i=0;i<m;i++) if (c>>i&1) d |= 1<<pp[i];
            for (int j=1;j<m;j++) for (int i=0;i<j;i++) if (c>>(m+pairpos[i][j])&1) d |= 1<<(m+pairpos[pp[i]][pp[j]]);
            rep[d]=ntypes; }
        ntypes++;
    }
    memcpy(canon,rep,sizeof(int)*size); free(rep);
}
static u64 *hist;      /* hist[x*ntypes + type] */
static void count_root(int x) {
    u64 *h = hist + (size_t)x*ntypes; int o[MAXN]; int no=0;
    for (int v=0;v<n;v++) if (v!=x) o[no++]=v;
    int v0,v1,v2,v3,v4;
    if (m==3) {
        for (int i0=0;i0<no;i0++) { v0=o[i0]; int c0=a[x][v0];
         for (int i1=i0+1;i1<no;i1++) { v1=o[i1]; int c1=c0|a[x][v1]<<1|a[v0][v1]<<(m+pairpos[0][1]);
          for (int i2=i1+1;i2<no;i2++) { v2=o[i2]; int c2=c1|a[x][v2]<<2|a[v0][v2]<<(m+pairpos[0][2])|a[v1][v2]<<(m+pairpos[1][2]);
           h[canon[c2]]++; } } }
    } else if (m==4) {
        for (int i0=0;i0<no;i0++) { v0=o[i0]; int c0=a[x][v0];
         for (int i1=i0+1;i1<no;i1++) { v1=o[i1]; int c1=c0|a[x][v1]<<1|a[v0][v1]<<(m+pairpos[0][1]);
          for (int i2=i1+1;i2<no;i2++) { v2=o[i2]; int c2=c1|a[x][v2]<<2|a[v0][v2]<<(m+pairpos[0][2])|a[v1][v2]<<(m+pairpos[1][2]);
           for (int i3=i2+1;i3<no;i3++) { v3=o[i3]; int c3=c2|a[x][v3]<<3|a[v0][v3]<<(m+pairpos[0][3])|a[v1][v3]<<(m+pairpos[1][3])|a[v2][v3]<<(m+pairpos[2][3]);
            h[canon[c3]]++; } } } }
    } else {
        for (int i0=0;i0<no;i0++) { v0=o[i0]; int c0=a[x][v0];
         for (int i1=i0+1;i1<no;i1++) { v1=o[i1]; int c1=c0|a[x][v1]<<1|a[v0][v1]<<(m+pairpos[0][1]);
          for (int i2=i1+1;i2<no;i2++) { v2=o[i2]; int c2=c1|a[x][v2]<<2|a[v0][v2]<<(m+pairpos[0][2])|a[v1][v2]<<(m+pairpos[1][2]);
           for (int i3=i2+1;i3<no;i3++) { v3=o[i3]; int c3=c2|a[x][v3]<<3|a[v0][v3]<<(m+pairpos[0][3])|a[v1][v3]<<(m+pairpos[1][3])|a[v2][v3]<<(m+pairpos[2][3]);
            for (int i4=i3+1;i4<no;i4++) { v4=o[i4]; int c4=c3|a[x][v4]<<4|a[v0][v4]<<(m+pairpos[0][4])|a[v1][v4]<<(m+pairpos[1][4])|a[v2][v4]<<(m+pairpos[2][4])|a[v3][v4]<<(m+pairpos[3][4]);
             h[canon[c4]]++; } } } } }
    }
}
int main(int argc,char**argv) {
    if (argc<2) { fprintf(stderr,"usage: rooted T [-v] < g6\n"); return 1; }
    T=atoi(argv[1]); m=T-1; if (m<3||m>5) { fprintf(stderr,"T must be 4, 5 or 6\n"); return 1; }
    int verbose = argc>2 && !strcmp(argv[2],"-v");
    build_canon(); hist = malloc(sizeof(u64)*MAXN*ntypes);
    static char line[4096]; int idx=0;
    printf("idx,n,T,classes,hash\n");
    while (fgets(line,sizeof line,stdin)) {
        if (!read_g6(line)) continue; idx++;
        memset(hist,0,sizeof(u64)*MAXN*ntypes);
        for (int x=0;x<n;x++) count_root(x);
        int cls[MAXN]; int rep[MAXN]; int nc=0; u64 hs[MAXN];
        for (int x=0;x<n;x++) { int f=-1;
            for (int j=0;j<nc;j++) if (!memcmp(hist+(size_t)x*ntypes,hist+(size_t)rep[j]*ntypes,sizeof(u64)*ntypes)) { f=j; break; }
            if (f<0) { rep[nc]=x; f=nc++; } cls[x]=f;
            u64 h=1469598103934665603ULL; for (int t=0;t<ntypes;t++) { h^=hist[(size_t)x*ntypes+t]+0x9E3779B97F4A7C15ULL*(t+1); h*=1099511628211ULL; } hs[x]=h; }
        /* order-independent hash of the multiset */
        u64 H=0, H2=1; for (int x=0;x<n;x++) { H+=hs[x]; H2*= (hs[x]|1); }
        printf("%d,%d,%d,%d,%016llx\n",idx,n,T,nc,(unsigned long long)(H^H2));
        if (verbose) { printf("  class:"); for (int x=0;x<n;x++) printf(" %d",cls[x]); printf("\n"); }
        fflush(stdout);
    }
    return 0;
}
