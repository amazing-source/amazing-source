/* CODE99.md Theorem 10.2 (g >= 28): exhaustive search over pairs of stars X_x, X_x' on one line through v.
   The 24 residuals have Gram G = (1 - 2A - P0) mod 7, diagonal 5, where A = star matching Mx on X_x,
   star matching Mb on X_x', and the cross matching phi (mu-skeleton (c)).  rank G <= m = g - 14.
   Mx runs over orbit representatives of S6 wr Z2, Mb over all given matchings, phi by depth-first search.
   Pruning: rank(G) >= rk + rank(Schur complement of an invertible rk x rk block of the X_x Gram, restricted
   to the X_x' vertices placed so far); a branch is cut when this exceeds T.  Leaves report the exact rank.
   Usage: ./code99_two_star_dfs T datafile [lo hi]    (datafile from code99_two_star_dfs_prep.py)
   Search written by agent GG1 (this session); reviewed and re-run for the record. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define P 7
int P0[24][24], nx, nb, Mxs[64][12], Mbs[10395][12];
int inv7[7]={0,1,4,5,2,3,6};
int T, I[12], rk, Ginv[12][12], Gx[12][12];
int *Mb, *Mx; int partner[12], used[12]; long nodes=0, leaves=0, hist[30]; int best=99;
static inline int md(int a){a%=P; return a<0?a+P:a;}
int Gb(int t,int u){ if(t==u) return 5; return md(1-2*(Mb[t]==u)-P0[12+t][12+u]); }
int Gc(int s,int t){ return md(1-2*(partner[t]==s)-P0[s][12+t]); }
int rankn(int n,int a[][12]){ int m[12][12]; for(int i=0;i<n;i++)for(int j=0;j<n;j++)m[i][j]=a[i][j]; int r=0;
 for(int c=0;c<n&&r<n;c++){int pv=-1;for(int i=r;i<n;i++)if(m[i][c]){pv=i;break;} if(pv<0)continue;
  for(int j=0;j<n;j++){int t=m[r][j];m[r][j]=m[pv][j];m[pv][j]=t;}
  int iv=inv7[m[r][c]]; for(int j=0;j<n;j++)m[r][j]=m[r][j]*iv%P;
  for(int i=0;i<n;i++)if(i!=r&&m[i][c]){int f=m[i][c];for(int j=0;j<n;j++)m[i][j]=md(m[i][j]-f*m[r][j]);}
  r++;} return r;}
int full24(){ // full rank of 24x24 gram with current partner (all assigned)
 static int m[24][24]; int n=24;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){ int v;
  if(i==j)v=5; else if(i<12&&j<12) v=md(1-2*(Mx[i]==j)-P0[i][j]);
  else if(i>=12&&j>=12) v=Gb(i-12,j-12);
  else if(i<12) v=Gc(i,j-12); else v=Gc(j,i-12);
  m[i][j]=v;}
 int r=0; for(int c=0;c<n&&r<n;c++){int pv=-1;for(int i=r;i<n;i++)if(m[i][c]){pv=i;break;} if(pv<0)continue;
  for(int j=0;j<n;j++){int t=m[r][j];m[r][j]=m[pv][j];m[pv][j]=t;}
  int iv=inv7[m[r][c]]; for(int j=0;j<n;j++)m[r][j]=m[r][j]*iv%P;
  for(int i=0;i<n;i++)if(i!=r&&m[i][c]){int f=m[i][c];for(int j=0;j<n;j++)m[i][j]=md(m[i][j]-f*m[r][j]);}
  r++;} return r;}
int cv[12][12]; // c_t on I
int setupMx(){ // find independent rows I of Gx, inverse of G_II
 for(int i=0;i<12;i++)for(int j=0;j<12;j++) Gx[i][j]= i==j?5:md(1-2*(Mx[i]==j)-P0[i][j]);
 // greedy pick
 rk=11; int sel[12]; for(int i=0;i<11;i++)sel[i]=i; int r12=rankn(12,Gx); if(r12!=11) return -1;
 for(int a=0;a<rk;a++)I[a]=sel[a];
 int n=rk; int m[12][24]; for(int a=0;a<n;a++){for(int b=0;b<n;b++){m[a][b]=Gx[I[a]][I[b]];m[a][n+b]=(a==b);}}
 for(int c=0;c<n;c++){int pv=-1;for(int i=c;i<n;i++)if(m[i][c]){pv=i;break;} if(pv<0)return -1;
  for(int j=0;j<2*n;j++){int t=m[c][j];m[c][j]=m[pv][j];m[pv][j]=t;}
  int iv=inv7[m[c][c]]; for(int j=0;j<2*n;j++)m[c][j]=m[c][j]*iv%P;
  for(int i=0;i<n;i++)if(i!=c&&m[i][c]){int f=m[i][c];for(int j=0;j<2*n;j++)m[i][j]=md(m[i][j]-f*m[c][j]);}}
 for(int a=0;a<n;a++)for(int b=0;b<n;b++)Ginv[a][b]=m[a][n+b];
 return rk;}
int Hmat[12][12];
int order[12];
void dfs(int k){
 nodes++;
 if(k==12){ leaves++; int r=full24(); if(r<best){best=r; printf("new best rank %d\n",r); fflush(stdout);} if(r<30)hist[r]++; return;}
 int t=k;
 for(int s=0;s<12;s++){ if(used[s])continue;
  partner[t]=s; used[s]=1;
  // consistency: sum_s' Gc(s',t) == 0 mod 7 (relation sum z_s = 0) only if rank deficiency 1
  int ok=1;
  // cross vector on I
  for(int a=0;a<rk;a++) cv[t][a]=Gc(I[a],t);
  // H row/col
  for(int u=0;u<=k&&ok;u++){ // u<=t
    long q=0; for(int a=0;a<rk;a++){ long w=0; for(int b=0;b<rk;b++) w+=Ginv[a][b]*cv[u][b]; q+= (w%P)*cv[t][a]; }
    int h=md(Gb(t,u)-(int)(q%P)); Hmat[t][u]=Hmat[u][t]=h; }
  // rank of H_{k+1}
  int a2[12][12]; for(int i=0;i<=k;i++)for(int j=0;j<=k;j++)a2[i][j]=Hmat[i][j];
  int r=rankn(k+1,a2);
  if(rk+r>T) ok=0;
  if(ok) dfs(k+1);
  used[s]=0; partner[t]=-1; }
}
int main(int argc,char**argv){
 T=atoi(argv[1]); FILE*f=fopen(argv[2],"r");
 for(int i=0;i<24;i++)for(int j=0;j<24;j++)fscanf(f,"%d",&P0[i][j]);
 fscanf(f,"%d",&nx); for(int i=0;i<nx;i++){int pr[12]; for(int j=0;j<12;j++)fscanf(f,"%d",&pr[j]); for(int j=0;j<12;j++){Mxs[i][j]=0;} for(int e=0;e<6;e++){int a=pr[2*e],b=pr[2*e+1];Mxs[i][a]=b;Mxs[i][b]=a;}}
 fscanf(f,"%d",&nb); for(int i=0;i<nb;i++){int pr[12]; for(int j=0;j<12;j++)fscanf(f,"%d",&pr[j]); for(int e=0;e<6;e++){int a=pr[2*e],b=pr[2*e+1];Mbs[i][a]=b;Mbs[i][b]=a;}}
 int lo=argc>3?atoi(argv[3]):0, hi=argc>4?atoi(argv[4]):nx;
 for(int xi=lo;xi<hi&&xi<nx;xi++){ Mx=Mxs[xi]; int r=setupMx(); printf("Mx rep %d: star rank %d\n",xi,r); fflush(stdout); if(r<0)continue;
  for(int bi=0;bi<nb;bi++){ Mb=Mbs[bi]; memset(used,0,sizeof(used)); for(int i=0;i<12;i++)partner[i]=-1; dfs(0);} 
  printf("Mx rep %d done nodes %ld leaves %ld best %d\n",xi,nodes,leaves,best); fflush(stdout);}
 for(int r=0;r<30;r++)if(hist[r])printf("rank %d: %ld\n",r,hist[r]);
}
