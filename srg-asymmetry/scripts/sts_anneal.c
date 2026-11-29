/*
 * sts_anneal.c -- random Steiner triple systems of order v with few (or no) Pasch configurations.
 *
 *   sts_anneal V COUNT SEED [TARGET_PASCH [MAXSTEPS]]
 *
 * 1. Stinson's hill climbing gives a random STS(v).
 * 2. Simulated annealing on the number of Pasch configurations.  A move is a cycle switch:
 *    pick points a,b; the graph on the other points with edges {x,y} such that axy or bxy is a
 *    block is a union of even cycles; exchanging a and b along one cycle gives another STS(v).
 *    (Cycle switches connect all STS(19).)
 * Every system reaching TARGET_PASCH (default 0) is printed as one line: the b triples "a,b,c;...".
 * With TARGET_PASCH = -1 the plain hill-climbing systems are printed (random STS, no annealing).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define MAXV 64
static int v; static int T[MAXV][MAXV];           /* T[a][b] = third point of the block through a,b; -1 if none */
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rint_(int m){ return (int)(rnd()%m); }
static double runif(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void hillclimb(void) {
    for (int a=0;a<v;a++) for (int b=0;b<v;b++) T[a][b]=-1;
    int nb=0, B=v*(v-1)/6; int deg[MAXV]; memset(deg,0,sizeof deg);
    while (nb<B) {
        int x; do x=rint_(v); while (deg[x]==(v-1)/2);
        int y,z; do y=rint_(v); while (y==x || T[x][y]>=0);
        do z=rint_(v); while (z==x || z==y || T[x][z]>=0);
        if (T[y][z]<0) { nb++; deg[x]++;deg[y]++;deg[z]++; }
        else { int w=T[y][z]; T[w][y]=T[y][w]=T[w][z]=T[z][w]=-1; deg[w]--; deg[x]++; }
        T[x][y]=T[y][x]=z; T[x][z]=T[z][x]=y; T[y][z]=T[z][y]=x;
    }
}
static int pasch(void) {
    int c=0;
    for (int p=0;p<v;p++) for (int a=0;a<v;a++) { if (a==p) continue; int b=T[p][a]; if (b<a) continue;
        for (int c2=a+1;c2<v;c2++) { if (c2==p||c2==b) continue; int d=T[p][c2]; if (d<c2) continue;
            /* blocks {p,a,b},{p,c2,d}, a<b, c2<d, a<c2 */
            if (T[a][c2]==T[b][d]) c++;
            if (T[a][d]==T[b][c2]) c++;
        } }
    return c/3*0 + c;      /* each Pasch is counted once per pair of its lines through each of its 6 points: 6 times */
}
/* cycle switch of a,b along the cycle containing start (start != a,b,T[a][b]) */
static int cyc[MAXV]; static int clen;
static void find_cycle(int a,int b,int start) {
    clen=0; int x=start; int usea=1;
    do { cyc[clen++]=x; x = usea ? T[a][x] : T[b][x]; usea=!usea; } while (x!=start);
}
static void do_switch(int a,int b) {
    /* cyc: x0 -a- x1 -b- x2 -a- x3 ... ; blocks {a,x0,x1},{b,x1,x2},{a,x2,x3},... become {b,x0,x1},{a,x1,x2},... */
    for (int i=0;i<clen;i++) { int x=cyc[i], y=cyc[(i+1)%clen]; int old = (i%2==0)?a:b, nw=(i%2==0)?b:a;
        T[x][y]=T[y][x]=nw; (void)old; }
    for (int i=0;i<clen;i++) { int x=cyc[i], y=cyc[(i+1)%clen]; int nw=(i%2==0)?b:a;
        T[nw][x]=y; T[x][nw]=y; T[nw][y]=x; T[y][nw]=x; }
}
static void print_sys(void) {
    int first=1;
    for (int a=0;a<v;a++) for (int b=a+1;b<v;b++) { int c=T[a][b]; if (c>b) { printf("%s%d,%d,%d",first?"":";",a,b,c); first=0; } }
    printf("\n"); fflush(stdout);
}
int main(int argc,char**argv) {
    if (argc<4) { fprintf(stderr,"usage: sts_anneal V COUNT SEED [TARGET [MAXSTEPS]]\n"); return 1; }
    v=atoi(argv[1]); int count=atoi(argv[2]); rs=strtoull(argv[3],0,10)*0x9E3779B97F4A7C15ULL+88172645463325252ULL;
    int target = argc>4?atoi(argv[4]):0; long maxsteps = argc>5?atol(argv[5]):20000000L;
    for (int i=0;i<20;i++) rnd();
    int found=0; long tries=0;
    while (found<count) {
        hillclimb(); tries++;
        if (target<0) { print_sys(); found++; continue; }
        int cost=pasch()/6; double temp=0.6;
        long step=0;
        for (; step<maxsteps && cost>target; step++) {
            int a=rint_(v), b; do b=rint_(v); while (b==a);
            int c=T[a][b]; int s; do s=rint_(v); while (s==a||s==b||s==c);
            find_cycle(a,b,s);
            if (clen==v-3) continue;                 /* whole cycle: just renames a and b */
            do_switch(a,b);
            int nc=pasch()/6;
            if (nc<=cost || runif()<exp((cost-nc)/temp)) cost=nc;
            else { /* undo: the same cycle, switched back */ find_cycle(a,b,s); do_switch(a,b); }
            if ((step&0xfffff)==0xfffff) temp = temp>0.25?temp*0.97:0.6;
        }
        if (cost<=target) { print_sys(); found++; fprintf(stderr,"found %d after %ld steps (try %ld)\n",found,step,tries); }
    }
    return 0;
}
