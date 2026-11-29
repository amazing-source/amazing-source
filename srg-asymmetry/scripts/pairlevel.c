/*
 * pairlevel.c -- pair-rooted induced subgraph counts with colour refinement.
 *
 *   pairlevel T [-v] < graphs.g6          (T = 4, 5 or 6;  n <= 64)
 *
 * For every ordered pair (x,y), x != y, the vector P_T(x,y): the number of (T-2)-subsets Z of the
 * other vertices, by isomorphism type of the graph induced on {x,y} u Z with x and y distinguished
 * (in this order).  The T-vertex condition says that P_T(x,y) depends only on whether x ~ y.
 * The pairs are coloured by their vectors and the vertices are then refined:
 *   colour(x) <- multiset over y of (pair colour(x,y), colour(y)),   until stable.
 * Vertices in one orbit of Aut(G) always end in one class.
 *
 *   idx,n,T,edge_cols,nonedge_cols,classes,rounds
 *
 *   edge_cols / nonedge_cols   number of distinct vectors on ordered adjacent / non-adjacent pairs
 *                              (1 and 1  <=>  the T-vertex condition)
 *   classes                    number of vertex classes after refinement
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXN 64
typedef uint64_t u64;
static int n; static unsigned char a[MAXN][MAXN];
static int T, m, nb, ntypes; static int *canon; static int pairpos[4][4];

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
/* code: 2 zone bits per z (bits 2i, 2i+1), then pair bits at 2m + pairpos[i][j] */
static void build_canon(void) {
    int p=0; for (int j=1;j<m;j++) for (int i=0;i<j;i++) pairpos[i][j]=pairpos[j][i]=p++;
    nb = 2*m + p; int size=1<<nb; canon = malloc(sizeof(int)*size);
    for (int c=0;c<size;c++) canon[c]=-1;
    int perms[24][4]; int nperm=0; int tot=1; for (int i=0;i<m;i++) tot*=m;
    for (int x=0;x<tot;x++) { int y=x, ok=1, used[4]={0,0,0,0}, pp[4];
        for (int i=0;i<m;i++) { pp[i]=y%m; y/=m; if (used[pp[i]]) ok=0; used[pp[i]]=1; }
        if (ok) { memcpy(perms[nperm++],pp,sizeof(int)*4); } }
    ntypes=0;
    for (int c=0;c<size;c++) { if (canon[c]>=0) continue;
        for (int q=0;q<nperm;q++) { int *pp=perms[q]; int d=0;
            for (int i=0;i<m;i++) d |= ((c>>(2*i))&3) << (2*pp[i]);
            for (int j=1;j<m;j++) for (int i=0;i<j;i++) if (c>>(2*m+pairpos[i][j])&1) d |= 1<<(2*m+pairpos[pp[i]][pp[j]]);
            canon[d]=ntypes; }
        ntypes++; }
}
static int cmp_u64(const void *x,const void *y){u64 p=*(const u64*)x,q=*(const u64*)y;return p<q?-1:p>q;}
static u64 h1[MAXN][MAXN], h2[MAXN][MAXN];
static int pc[MAXN][MAXN];

int main(int argc,char**argv) {
    if (argc<2) { fprintf(stderr,"usage: pairlevel T [-v] < g6\n"); return 1; }
    T=atoi(argv[1]); m=T-2; if (m<2||m>4) { fprintf(stderr,"T must be 4, 5 or 6\n"); return 1; }
    int verbose = argc>2 && !strcmp(argv[2],"-v");
    build_canon(); unsigned *hist = calloc(ntypes,sizeof(unsigned));
    static char line[4096]; int idx=0;
    printf("idx,n,T,edge_cols,nonedge_cols,classes,rounds\n");
    while (fgets(line,sizeof line,stdin)) {
        if (!read_g6(line)) continue; idx++;
        for (int x=0;x<n;x++) for (int y=0;y<n;y++) { if (x==y) continue;
            int o[MAXN], z[MAXN], no=0;
            for (int v=0;v<n;v++) if (v!=x && v!=y) { o[no]=v; z[no]=a[x][v]|(a[y][v]<<1); no++; }
            memset(hist,0,sizeof(unsigned)*ntypes);
            if (m==2) {
                for (int i0=0;i0<no;i0++) for (int i1=i0+1;i1<no;i1++)
                    hist[canon[z[i0]|(z[i1]<<2)|(a[o[i0]][o[i1]]<<(4+pairpos[0][1]))]]++;
            } else if (m==3) {
                for (int i0=0;i0<no;i0++) for (int i1=i0+1;i1<no;i1++) { int c1=z[i0]|(z[i1]<<2)|(a[o[i0]][o[i1]]<<(6+pairpos[0][1]));
                    for (int i2=i1+1;i2<no;i2++)
                        hist[canon[c1|(z[i2]<<4)|(a[o[i0]][o[i2]]<<(6+pairpos[0][2]))|(a[o[i1]][o[i2]]<<(6+pairpos[1][2]))]]++; }
            } else {
                for (int i0=0;i0<no;i0++) for (int i1=i0+1;i1<no;i1++) { int c1=z[i0]|(z[i1]<<2)|(a[o[i0]][o[i1]]<<(8+pairpos[0][1]));
                    for (int i2=i1+1;i2<no;i2++) { int c2=c1|(z[i2]<<4)|(a[o[i0]][o[i2]]<<(8+pairpos[0][2]))|(a[o[i1]][o[i2]]<<(8+pairpos[1][2]));
                        for (int i3=i2+1;i3<no;i3++)
                            hist[canon[c2|(z[i3]<<6)|(a[o[i0]][o[i3]]<<(8+pairpos[0][3]))|(a[o[i1]][o[i3]]<<(8+pairpos[1][3]))|(a[o[i2]][o[i3]]<<(8+pairpos[2][3]))]]++; } }
            }
            u64 p=1469598103934665603ULL, q=0x9E3779B97F4A7C15ULL;
            for (int t=0;t<ntypes;t++) { p^=hist[t]; p*=1099511628211ULL; q = (q<<7|q>>57) + hist[t]*0xC2B2AE3D27D4EB4FULL + t; q*=0x165667B19E3779F9ULL; }
            h1[x][y]=p; h2[x][y]=q;
        }
        /* pair colours: ids of distinct (h1,h2, adjacency) */
        static u64 keys[MAXN*MAXN][3]; int nk=0; int ecols=0, ncols=0;
        for (int x=0;x<n;x++) for (int y=0;y<n;y++) { if (x==y) continue; int f=-1;
            for (int j=0;j<nk;j++) if (keys[j][0]==h1[x][y] && keys[j][1]==h2[x][y] && keys[j][2]==a[x][y]) { f=j; break; }
            if (f<0) { keys[nk][0]=h1[x][y]; keys[nk][1]=h2[x][y]; keys[nk][2]=a[x][y]; f=nk++; if (a[x][y]) ecols++; else ncols++; }
            pc[x][y]=f; }
        int col[MAXN]; for (int x=0;x<n;x++) col[x]=0; int nc=1, rounds=0;
        for (;;) {
            static u64 sig[MAXN][MAXN];
            for (int x=0;x<n;x++) { int mm=0; for (int y=0;y<n;y++) if (y!=x) sig[x][mm++]=((u64)pc[x][y]<<20)|(u64)col[y];
                qsort(sig[x],mm,sizeof(u64),cmp_u64); sig[x][n-1]=(u64)col[x]; }
            int newc[MAXN], rep[MAXN], mm=0;
            for (int x=0;x<n;x++) { int f=-1; for (int j=0;j<mm;j++) if (!memcmp(sig[x],sig[rep[j]],n*sizeof(u64))) { f=j; break; }
                if (f<0) { rep[mm]=x; f=mm++; } newc[x]=f; }
            rounds++;
            if (mm==nc) break;
            nc=mm; memcpy(col,newc,sizeof(int)*n);
        }
        printf("%d,%d,%d,%d,%d,%d,%d\n",idx,n,T,ecols,ncols,nc,rounds);
        if (verbose) { printf("  class:"); for (int x=0;x<n;x++) printf(" %d",col[x]); printf("\n"); }
        fflush(stdout);
    }
    return 0;
}
