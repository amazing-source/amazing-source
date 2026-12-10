/* CODE99.md Theorem 10.2 (g >= 30): exhaustive search over pairs of stars of ALL transport types on one line.
   Mx runs over the 11 orbit representatives of S6 wr Z2 (one per transport type), Mb over the orbits of
   Stab(Mx) on the 10395 matchings (3580 pair-orbits; data file from code99_two_star_dfs_all_prep.py),
   phi by depth-first search.  The pivot star is the one of larger Gram rank rk; with I an invertible
   rk x rk principal block of its Gram and R the rest of that star, a branch is cut when
   rk + rank(Schur complement on R and the placed vertices of the other star) > T.  Leaves give the exact rank.
   With the last argument 1 (default), pairs with type(Mb) < type(Mx) are skipped (star swap); 0 runs all.
   Usage: ./two_star_dfs_all T datafile xlo xhi [blo bhi] [onlyge]
   Search written by agent GG2 (this session); code-reviewed, reduced and unreduced runs agree. */
// GG2: exhaustive joint-rank search. usage: ts2 T data xlo xhi [blo bhi] [minrep]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define P 7
static int P0[24][24], C0[12][12];
static int NX, MX[11][12], MXT[11];
static int *NBs; 
static int MBlist[11][1100][12]; static int MBT[11][1100], MBSZ[11][1100], NB[11];
static const int inv7[7]={0,1,4,5,2,3,6};
static inline int md(int a){a%=P; return a<0?a+P:a;}
static int T;
static int GA[12][12], GB[12][12]; // star a (full), star b
static int rkA, I[12], R[12], nR; static int Ainv[12][12];
static int ordb[12]; static int partner[12]; static int usedA[12];
static long nodes, leaves; static int best; static int bestphi[12]; static long hist[30];
static int ranka(int n,int a[][12]);
static int rankN(int n, int a[][24]){
  int m[24][24]; for(int i=0;i<n;i++)for(int j=0;j<n;j++)m[i][j]=a[i][j];
  int r=0;
  for(int c=0;c<n&&r<n;c++){int pv=-1;for(int i=r;i<n;i++)if(m[i][c]){pv=i;break;} if(pv<0)continue;
    if(pv!=r)for(int j=c;j<n;j++){int t=m[r][j];m[r][j]=m[pv][j];m[pv][j]=t;}
    int iv=inv7[m[r][c]];
    for(int i=r+1;i<n;i++)if(m[i][c]){int f=m[i][c]*iv%P; for(int j=c;j<n;j++){m[i][j]-=f*m[r][j]; m[i][j]%=P; if(m[i][j]<0)m[i][j]+=P;}}
    r++;}
  return r;}
static void gram(int *M,int g[12][12]){ for(int i=0;i<12;i++)for(int j=0;j<12;j++) g[i][j]= i==j?5:md(1-2*(M[i]==j)-P0[i][j]); }
static int rank12(int g[12][12]){ int a[24][24]; for(int i=0;i<12;i++)for(int j=0;j<12;j++)a[i][j]=g[i][j]; return rankN(12,a);}
// setup: pick maximal invertible principal subset I of GA by greedy pivoting
static int setupA(){
  rkA=0; nR=0; int n=12;
  int sel[12],ns=0; int full=rank12(GA); int found=0;
  for(unsigned mask=0;mask<4096&&!found;mask++){ if(__builtin_popcount(mask)!=full)continue;
    int ix[12],t=0; for(int i=0;i<12;i++)if(mask>>i&1)ix[t++]=i;
    int a[24][24]; for(int p=0;p<t;p++)for(int q=0;q<t;q++)a[p][q]=GA[ix[p]][ix[q]];
    if(rankN(t,a)==t){found=1;ns=t;for(int i=0;i<t;i++)sel[i]=ix[i];} }
  if(!found){fprintf(stderr,"setup fail\n");exit(1);}
  rkA=ns; for(int k=0;k<ns;k++)I[k]=sel[k];
  nR=0; for(int i=0;i<12;i++){int in=0;for(int k=0;k<ns;k++)if(sel[k]==i)in=1; if(!in)R[nR++]=i;}
  // inverse of GA[I,I]
  int n2=ns; int m[12][24];
  for(int a=0;a<n2;a++){for(int b=0;b<n2;b++){m[a][b]=GA[I[a]][I[b]];m[a][n2+b]=(a==b);}}
  for(int c=0;c<n2;c++){int pv=-1;for(int i=c;i<n2;i++)if(m[i][c]){pv=i;break;} if(pv<0){fprintf(stderr,"sing\n");exit(1);}
    for(int j=0;j<2*n2;j++){int t=m[c][j];m[c][j]=m[pv][j];m[pv][j]=t;}
    int iv=inv7[m[c][c]]; for(int j=0;j<2*n2;j++)m[c][j]=m[c][j]*iv%P;
    for(int i=0;i<n2;i++)if(i!=c&&m[i][c]){int f=m[i][c];for(int j=0;j<2*n2;j++)m[i][j]=md(m[i][j]-f*m[c][j]);}}
  for(int a=0;a<n2;a++)for(int b=0;b<n2;b++)Ainv[a][b]=m[a][n2+b];
  return rkA; }
// order of b vertices: greedy to maximize rank growth of GB principal submatrices
static void orderB(){
  int sel[12],ns=0,used[12]={0};
  for(int step=0;step<12;step++){
    int bestc=-1,bestr=-1;
    for(int c=0;c<12;c++){ if(used[c])continue; int a[24][24]; int t=ns+1; int ix[12]; for(int k=0;k<ns;k++)ix[k]=sel[k]; ix[ns]=c;
      for(int p=0;p<t;p++)for(int q=0;q<t;q++)a[p][q]=GB[ix[p]][ix[q]];
      int r=rankN(t,a); if(r>bestr){bestr=r;bestc=c;} }
    sel[ns++]=bestc; used[bestc]=1; }
  for(int i=0;i<12;i++)ordb[i]=sel[i]; }
// cross entry between a-vertex s and b-vertex t given partner[t] (a-vertex)
static inline int Cg(int s,int t){ return md(1-2*(partner[t]==s)-C0[s][t]); }
// Schur data
static int Nmat[24][24]; // current matrix over (R rows ∪ assigned t)
static int cv[12][12]; // cv[kidx][a] = C(I[a], t_k)
static int Hm[12][12]; // H entries
static int Cp[12][12]; // C'(r, k)
static int fullrank(){ // rank of whole 24x24
  int a[24][24]; 
  for(int i=0;i<12;i++)for(int j=0;j<12;j++){a[i][j]=GA[i][j]; a[12+i][12+j]=GB[i][j];}
  for(int s=0;s<12;s++)for(int t=0;t<12;t++){int v=Cg(s,t); a[s][12+t]=v; a[12+t][s]=v;}
  return rankN(24,a);}
static void dfs(int k){
  nodes++;
  if(k==12){ leaves++; int r=fullrank(); hist[r<30?r:29]++; if(r<best){best=r; memcpy(bestphi,partner,sizeof(partner));} return; }
  int t=ordb[k];
  for(int s=0;s<12;s++){ if(usedA[s])continue;
    partner[t]=s; usedA[s]=1;
    // compute column data for t at position k
    for(int a=0;a<rkA;a++) cv[k][a]=Cg(I[a],t);
    // w = Ainv * cv
    int w[12]; for(int a=0;a<rkA;a++){int x=0;for(int b=0;b<rkA;b++)x+=Ainv[a][b]*cv[k][b]; w[a]=x%P;}
    for(int r=0;r<nR;r++){ int x=Cg(R[r],t); for(int a=0;a<rkA;a++) x-=GA[R[r]][I[a]]*w[a]; Cp[r][k]=md(x);}
    for(int u=0;u<=k;u++){ int x=GB[t][ordb[u]]; int q=0; for(int a=0;a<rkA;a++) q+=w[a]*cv[u][a]; // w_t^T? need C_I,u^T Ainv C_I,t = cv[u]·w
      x-=q; Hm[k][u]=Hm[u][k]=md(x);}
    // matrix size nR+k+1
    int n=nR+k+1; int a[24][24];
    for(int i=0;i<nR;i++){for(int j=0;j<nR;j++)a[i][j]=0; for(int j=0;j<=k;j++){a[i][nR+j]=Cp[i][j];a[nR+j][i]=Cp[i][j];}}
    for(int i=0;i<=k;i++)for(int j=0;j<=k;j++)a[nR+i][nR+j]=Hm[i][j];
    int r=rankN(n,a);
    if(rkA+r<=T) dfs(k+1);
    usedA[s]=0; partner[t]=-1; }
}
int main(int argc,char**argv){
  T=atoi(argv[1]); FILE*f=fopen(argv[2],"r"); int xlo=atoi(argv[3]),xhi=atoi(argv[4]);
  int blo=argc>5?atoi(argv[5]):0, bhi=argc>6?atoi(argv[6]):1<<30; int onlyge=argc>7?atoi(argv[7]):1;
  for(int i=0;i<24;i++)for(int j=0;j<24;j++)fscanf(f,"%d",&P0[i][j]);
  for(int i=0;i<12;i++)for(int j=0;j<12;j++)C0[i][j]=P0[i][12+j];
  fscanf(f,"%d",&NX);
  for(int x=0;x<NX;x++){ int pr[12]; for(int j=0;j<12;j++)fscanf(f,"%d",&pr[j]); int ty,st,nb; fscanf(f,"%d %d %d",&ty,&st,&nb);
    for(int e=0;e<6;e++){MX[x][pr[2*e]]=pr[2*e+1];MX[x][pr[2*e+1]]=pr[2*e];} MXT[x]=ty; NB[x]=nb;
    for(int b=0;b<nb;b++){ int q[12]; for(int j=0;j<12;j++)fscanf(f,"%d",&q[j]); for(int e=0;e<6;e++){MBlist[x][b][q[2*e]]=q[2*e+1];MBlist[x][b][q[2*e+1]]=q[2*e];} fscanf(f,"%d %d",&MBT[x][b],&MBSZ[x][b]); } }
  for(int x=xlo;x<xhi&&x<NX;x++){
    for(int b=blo;b<bhi&&b<NB[x];b++){
      if(onlyge && MBT[x][b]<MXT[x]) continue;
      int *Ma=MX[x], *Mb=MBlist[x][b];
      int ra,rb; int g1[12][12],g2[12][12]; gram(Ma,g1); gram(Mb,g2); ra=rank12(g1); rb=rank12(g2);
      if(ra>=rb){ memcpy(GA,g1,sizeof g1); memcpy(GB,g2,sizeof g2);} else { memcpy(GA,g2,sizeof g1); memcpy(GB,g1,sizeof g2);} 
      setupA(); orderB();
      memset(partner,-1,sizeof partner); memset(usedA,0,sizeof usedA); nodes=leaves=0; best=99; memset(hist,0,sizeof hist);
      dfs(0);
      printf("PAIR %d %d b=%d sz=%d ra=%d rb=%d nodes=%ld leaves=%ld best=%d",x,MBT[x][b],b,MBSZ[x][b],ra,rb,nodes,leaves,best);
      if(best<99){ int ph[12]; int sw=ra<rb; for(int t=0;t<12;t++){ if(sw) ph[t]=bestphi[t]; else ph[bestphi[t]]=t; } printf(" phi="); for(int i=0;i<12;i++)printf("%d,",ph[i]); } 
      printf(" hist"); for(int r=0;r<30;r++)if(hist[r])printf(" %d:%ld",r,hist[r]); printf("\n"); fflush(stdout);
    }
  }
}
