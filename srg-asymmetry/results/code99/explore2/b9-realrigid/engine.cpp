// b9: REAL single-star completion engine for a line pair (mu,nu,phi) and point y.
// Modes:
//  ./engine pairs FILE Y NODELIM [seed]   Y = integer, or -1 = all 12 points
//  ./engine mat                           stdin: 49-char 0/1 rows (first 39 = H order) ; reports PSD/rank of K_s, K_r
// Pruning: partial Gram complements for K_s=27I-9A+J (PSD, total rank<=44) and K_r=44I+11A-2J (PSD, rank<=54)
// via incremental LDL^T (no pivoting; zero pivot => row of Schur complement must vanish).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <cmath>
#include <string>
#include <iostream>
#include <sstream>
#include <array>
#include <functional>
using namespace std;
typedef unsigned long long u64;
const double TOL=1e-7; int CAP=8;
long marginal=0;
#include <random>
static std::mt19937_64 rng(12345);
struct Fac{ double dg,ad,nn; double L[49][49]; double d[49]; };
static bool addv(Fac&F,int k,const signed char*adj){
  for(int j=0;j<k;j++){
    double s=adj[j]?F.ad:F.nn; const double*Lk=F.L[k],*Lj=F.L[j];
    for(int m=0;m<j;m++) s-=Lk[m]*Lj[m]*F.d[m];
    if(F.d[j]>0){F.L[k][j]=s/F.d[j];}
    else{ if(fabs(s)>TOL){ if(fabs(s)<1e-3) marginal++; return false;} F.L[k][j]=0; }
  }
  double dk=F.dg; for(int m=0;m<k;m++) dk-=F.L[k][m]*F.L[k][m]*F.d[m];
  if(dk<-TOL){ if(dk>-1e-3) marginal++; return false;}
  if(dk<TOL){ if(dk>1e-9&&dk<TOL) marginal++; dk=0;}
  F.d[k]=dk; return true;}
static void initFac(Fac&F,int which){ if(which==0){F.dg=28;F.ad=-8;F.nn=1;} else {F.dg=42;F.ad=9;F.nn=-2;} memset(F.L,0,sizeof F.L); memset(F.d,0,sizeof F.d);}
static inline int rk(Fac&F,int a,int b){int r=0;for(int i=a;i<b;i++) if(F.d[i]>0) r++; return r;}

// ---------------- config
struct Cfg{ int mu[12],nu[12],phi[12],phinv[12]; int y; int rho[12]; int cross[10][4]; int Ql[10]; };
int Nx[12][12],Ny[12][12],Kt[12][12];
static bool signvalid(Cfg&c){
  for(int y=0;y<12;y++)for(int S=0;S<12;S++){
    if(S==y){Nx[y][S]=Ny[y][S]=1-(c.phi[S]==S);}
    else{Nx[y][S]=2-(S==(y^1))-(c.mu[S]==y)-(c.phi[S]==y);Ny[y][S]=2-(S==(y^1))-(c.nu[S]==y)-(c.phinv[S]==y);}
    if(Nx[y][S]<0||Ny[y][S]<0) return false;}
  for(int S=0;S<12;S++)for(int T=0;T<12;T++){Kt[S][T]=(c.phi[S]==T)?1-(S==T):2-(S==T)-(c.phi[c.mu[S]]==T)-(c.phi[S]==c.nu[T]); if(Kt[S][T]<0) return false;}
  return true;}
const int NV=49;
struct Graph{ u64 adj[NV]; };
static void addedge(Graph&g,int a,int b){g.adj[a]|=1ULL<<b;g.adj[b]|=1ULL<<a;}
static void buildH(Cfg&c,Graph&g){
  memset(&g,0,sizeof g);
  for(int p=0;p<14;p++) addedge(g,0,1+p);
  addedge(g,1,2); for(int P=0;P<12;P+=2) addedge(g,3+P,3+P+1);
  for(int P=0;P<12;P++){addedge(g,15+P,3+P);addedge(g,27+P,3+P);addedge(g,1,15+P);addedge(g,2,27+P);addedge(g,15+P,15+c.mu[P]);addedge(g,27+P,27+c.nu[P]);addedge(g,15+P,27+c.phi[P]);}
}
static inline int idxT(Cfg&c,int t){return t==0?c.y:t==1?12+c.y:24+t-2;}
static void addY(Cfg&c,Graph&g,int i){ int Q=c.Ql[i]; addedge(g,39+i,3+c.y);addedge(g,39+i,3+Q);
  addedge(g,39+i,15+c.cross[i][0]);addedge(g,39+i,15+c.cross[i][1]);addedge(g,39+i,27+c.cross[i][2]);addedge(g,39+i,27+c.cross[i][3]);}
static void addrho(Cfg&c,Graph&g){ for(int t=0;t<12;t++) addedge(g,15+idxT(c,t),15+idxT(c,c.rho[t])); }
static bool legal_graph(Cfg&c){
  Graph g; buildH(c,g); addrho(c,g); for(int i=0;i<10;i++) addY(c,g,i);
  int full[4]={0,1,2,3+c.y};
  for(int a=0;a<NV;a++) if(__builtin_popcountll(g.adj[a])>14) return false;
  for(int a=0;a<NV;a++)for(int b=a+1;b<NV;b++){
    int cn=__builtin_popcountll(g.adj[a]&g.adj[b]); int adj=(g.adj[a]>>b)&1; int lim=adj?1:2;
    if(cn>lim) return false;
    bool fa=false; for(int k=0;k<4;k++) if(a==full[k]||b==full[k]) fa=true;
    if(fa&&cn!=lim) return false;}
  for(int k=0;k<4;k++) if(__builtin_popcountll(g.adj[full[k]])!=14) return false;
  return true;}
static bool L1partial(Cfg&c,int d,int*order,Graph&base){
  Graph g=base; for(int q=0;q<d;q++) addY(c,g,order[q]);
  for(int a=0;a<NV;a++) if(__builtin_popcountll(g.adj[a])>14) return false;
  for(int a=0;a<NV;a++)for(int b=a+1;b<NV;b++){int cn=__builtin_popcountll(g.adj[a]&g.adj[b]);int adj=(g.adj[a]>>b)&1; if(cn>(adj?1:2)) return false;}
  return true;}

// ---------------- search
Fac FS,FR; // factorisations; H part (0..38) fixed per pair
signed char Hadj[39][39];
struct Opt{ signed char a,b,c,d; };
vector<Opt> cand[10][2][2];
long nodeAt[12]; long nodes,nodelimit; bool limitHit;
int dx[12],dy[12]; bool usedE[12][12],usedF[12][12]; int kcnt[12][12];
int order[10]; Graph baseG; int nzs,nzr; int deepest;
static void rowfor(Cfg&c,int i,const Opt&o,signed char*adj){ // adjacency to H vertices only
  memset(adj,0,39); adj[3+c.y]=1; adj[3+c.Ql[i]]=1; adj[15+o.a]=1;adj[15+o.b]=1;adj[27+o.c]=1;adj[27+o.d]=1;}
static bool dfs(Cfg&c,int d){
  if(++nodes>nodelimit){limitHit=true;return false;}
  if(d>deepest) deepest=d; nodeAt[d]++;
  if(d==10){ for(int S=0;S<12;S++) if(dx[S]||dy[S]) return false; return legal_graph(c);}
  int i=order[d]; int tpos=2+i; int k=39+d;
  bool nE=(c.rho[0]==tpos), nF=(c.rho[1]==tpos);
  auto&cl=cand[i][nE][nF];
  signed char adj[49];
  for(auto&o:cl){
    int a=o.a,b=o.b,cc=o.c,dd=o.d;
    if(dx[a]<=0||dx[b]<=0||dy[cc]<=0||dy[dd]<=0) continue; if(usedE[a][b]||usedF[cc][dd]) continue;
    int S[2]={a,b},T[2]={cc,dd}; bool ok=true;
    for(int s=0;s<2&&ok;s++)for(int t=0;t<2;t++){ if(Kt[S[s]][T[t]]<=0||kcnt[S[s]][T[t]]+1>Kt[S[s]][T[t]]){ok=false;break;} }
    if(!ok) continue;
    for(int d2=0;d2<d&&ok;d2++){ int j=order[d2];
      int ie=0,jf=0; for(int s=0;s<2;s++)for(int s2=0;s2<2;s2++){ if(S[s]==c.cross[j][s2]) ie++; if(T[s]==c.cross[j][2+s2]) jf++; }
      bool adjy=(c.rho[tpos]==2+j);
      if(adjy?(ie+jf>0):(ie+jf>1)) ok=false; }
    if(!ok) continue;
    c.cross[i][0]=a;c.cross[i][1]=b;c.cross[i][2]=cc;c.cross[i][3]=dd;
    rowfor(c,i,o,adj); for(int d2=0;d2<d;d2++) adj[39+d2]=(c.rho[tpos]==2+order[d2]);
    if(!addv(FS,k,adj)) continue;
    int nzs0=nzs; if(FS.d[k]>0) nzs++;
    if(nzs>8){nzs=nzs0;continue;}
    if(!addv(FR,k,adj)){nzs=nzs0;continue;}
    int nzr0=nzr; if(FR.d[k]>0) nzr++;
    if(nzr>18){nzs=nzs0;nzr=nzr0;continue;}
    dx[a]--;dx[b]--;dy[cc]--;dy[dd]--; usedE[a][b]=usedF[cc][dd]=true;
    for(int s=0;s<2;s++)for(int t=0;t<2;t++) kcnt[S[s]][T[t]]++;
    bool r=L1partial(c,d+1,order,baseG)&&dfs(c,d+1);
    if(r) return true;
    dx[a]++;dx[b]++;dy[cc]++;dy[dd]++; usedE[a][b]=usedF[cc][dd]=false;
    for(int s=0;s<2;s++)for(int t=0;t<2;t++) kcnt[S[s]][T[t]]--;
    nzs=nzs0;nzr=nzr0;
    if(limitHit) return false;
  }
  return false;}


static void setup0(Cfg&c,vector<array<int,12>>&rhos){
  array<int,12> r; r.fill(-1);
  function<void(array<int,12>&)> rec=[&](array<int,12>&r){ int t=-1; for(int q=0;q<12;q++) if(r[q]<0){t=q;break;} if(t<0){rhos.push_back(r);return;}
      for(int u=t+1;u<12;u++) if(r[u]<0){r[t]=u;r[u]=t;rec(r);r[t]=r[u]=-1;} };
  if(c.phi[c.y]==c.y){ r[0]=1;r[1]=0; rec(r);} 
  else { for(int a=2;a<12;a++)for(int b=2;b<12;b++){ if(a==b) continue; array<int,12> q; q.fill(-1); q[0]=a;q[a]=0;q[1]=b;q[b]=1; rec(q);} }
}
// returns 1 feasible, 0 infeasible, -1 limit. stats: number of rho tried, rho passing single filter
static bool prep(Cfg&c,int&nsingle){
  buildH(c,baseG);
  // H factorisation
  initFac(FS,0);initFac(FR,1);
  for(int i=0;i<39;i++){ for(int j=0;j<i;j++) Hadj[i][j]=(baseG.adj[i]>>j)&1;
    if(!addv(FS,i,Hadj[i])||!addv(FR,i,Hadj[i])){ fprintf(stderr,"H not PSD?!\n"); return 0;} }
  // single-vertex candidate filter
  int Ql=0; for(int p=0;p<12;p++) if(p/2!=c.y/2) c.Ql[Ql++]=p;
  signed char adj[49]; nsingle=0;
  for(int i=0;i<10;i++)for(int e=0;e<2;e++)for(int f=0;f<2;f++) cand[i][e][f].clear();
  for(int i=0;i<10;i++){ int Q=c.Ql[i];
    for(int a=0;a<12;a++)for(int b=a+1;b<12;b++){ if(c.mu[a]==b||Nx[Q][a]<=0||Nx[Q][b]<=0) continue; int hyE=(a==c.y||b==c.y);
      for(int cc=0;cc<12;cc++)for(int dd=cc+1;dd<12;dd++){ if(c.nu[cc]==dd||Ny[Q][cc]<=0||Ny[Q][dd]<=0) continue; int hyF=(cc==c.y||dd==c.y);
        if(Kt[a][cc]<=0||Kt[a][dd]<=0||Kt[b][cc]<=0||Kt[b][dd]<=0) continue;
        Opt o={(signed char)a,(signed char)b,(signed char)cc,(signed char)dd}; rowfor(c,i,o,adj);
        if(!addv(FS,39,adj)||!addv(FR,39,adj)) continue;
        cand[i][hyE][hyF].push_back(o); nsingle++; }}}
  return true; }
static int solve(Cfg&c, long limit, long&nrho_done, long&nodesused, int&deepestOut, int&nsingle){
  if(!prep(c,nsingle)) return 0;
  vector<array<int,12>> rhos; setup0(c,rhos);
  nodes=0; nodelimit=limit; limitHit=false; deepest=0; nrho_done=0;
  int res=0; long PRL=getenv("PRL")?atol(getenv("PRL")):limit; long tot=0; bool exhaustAll=true;
  if(getenv("SHUF")) shuffle(rhos.begin(),rhos.end(),rng);
  for(auto&r:rhos){ if(tot>=limit){res=-1;exhaustAll=false;break;} nodes=0; nodelimit=PRL; limitHit=false;
    for(int t=0;t<12;t++) c.rho[t]=r[t];
    // quick: each Y must have nonempty candidate list
    int sz[10]; bool bad=false;
    for(int i=0;i<10;i++){ bool nE=(c.rho[0]==2+i),nF=(c.rho[1]==2+i); sz[i]=cand[i][nE][nF].size(); if(!sz[i]) bad=true; }
    nrho_done++; if(bad) continue;
    for(int i=0;i<10;i++) order[i]=i;
    sort(order,order+10,[&](int a,int b){return sz[a]<sz[b];});
    for(int S=0;S<12;S++){dx[S]=Nx[c.y][S];dy[S]=Ny[c.y][S];}
    memset(usedE,0,sizeof usedE);memset(usedF,0,sizeof usedF);memset(kcnt,0,sizeof kcnt);
    nzs=rk(FS,0,39); nzr=rk(FR,0,39); nzs-=36; nzr-=36; // counts relative to H rank 36
    Graph rb=baseG; addrho(c,rb); Graph keep=baseG; baseG=rb;
    bool f=dfs(c,0); baseG=keep;
    tot+=nodes; if(limitHit) exhaustAll=false;
    if(f){res=1;break;}
  }
  nodesused=tot; deepestOut=deepest; if(res==0&&!exhaustAll) res=-1; return res;}


static void printw(Cfg&c);
// ---- Knuth estimator of the number of PSD-feasible partial states per depth
#include <random>
long g_tot=0,g_zero=0,g_small[3]={0,0,0};
static void estimate(Cfg&c,int ndive,double*Nd,double&frac){
  vector<array<int,12>> rhos; setup0(c,rhos);
  for(int d=0;d<=10;d++) Nd[d]=0;
  signed char adj[49];
  for(int it=0;it<ndive;it++){
    auto&r=rhos[rng()%rhos.size()]; for(int t=0;t<12;t++) c.rho[t]=r[t];
    int sz[10]; bool bad=false; for(int i=0;i<10;i++){ bool nE=(c.rho[0]==2+i),nF=(c.rho[1]==2+i); sz[i]=cand[i][nE][nF].size(); if(!sz[i]) bad=true; }
    double w=rhos.size(); Nd[0]+=w; if(bad) continue;
    for(int i=0;i<10;i++) order[i]=i; sort(order,order+10,[&](int a,int b){return sz[a]<sz[b];});
    for(int S=0;S<12;S++){dx[S]=Nx[c.y][S];dy[S]=Ny[c.y][S];}
    memset(usedE,0,sizeof usedE);memset(usedF,0,sizeof usedF);memset(kcnt,0,sizeof kcnt);
    Graph rb=baseG; addrho(c,rb); Graph keep=baseG; baseG=rb; nzs=0;nzr=0;
    int cntS[64]; 
    for(int d=0;d<10;d++){
      int i=order[d]; int tpos=2+i; int k=39+d; bool nE=(c.rho[0]==tpos), nF=(c.rho[1]==tpos);
      vector<Opt> ch; int nzsb[1];
      for(auto&o:cand[i][nE][nF]){
        int a=o.a,b=o.b,cc=o.c,dd=o.d;
        if(dx[a]<=0||dx[b]<=0||dy[cc]<=0||dy[dd]<=0) continue; if(usedE[a][b]||usedF[cc][dd]) continue;
        int S[2]={a,b},T[2]={cc,dd}; bool ok=true;
        for(int s=0;s<2&&ok;s++)for(int t=0;t<2;t++){ if(Kt[S[s]][T[t]]<=0||kcnt[S[s]][T[t]]+1>Kt[S[s]][T[t]]){ok=false;break;} }
        if(!ok) continue;
        for(int d2=0;d2<d&&ok;d2++){ int j=order[d2]; int ie=0,jf=0; for(int s=0;s<2;s++)for(int s2=0;s2<2;s2++){ if(S[s]==c.cross[j][s2]) ie++; if(T[s]==c.cross[j][2+s2]) jf++; }
          bool adjy=(c.rho[tpos]==2+j); if(adjy?(ie+jf>0):(ie+jf>1)) ok=false; }
        if(!ok) continue;
        c.cross[i][0]=a;c.cross[i][1]=b;c.cross[i][2]=cc;c.cross[i][3]=dd;
        rowfor(c,i,o,adj); for(int d2=0;d2<d;d2++) adj[39+d2]=(c.rho[tpos]==2+order[d2]);
        if(!addv(FS,k,adj)) continue; if(nzs+(FS.d[k]>0)>CAP) continue;
        if(!addv(FR,k,adj)) continue;
        if(!L1partial(c,d+1,order,baseG)) continue;
        if(d==8){ g_tot++; double dv=FS.d[k]; if(dv==0) g_zero++; else { if(dv<1e-2) g_small[0]++; if(dv<1e-1) g_small[1]++; if(dv<1) g_small[2]++; } }
        ch.push_back(o); }
      if(ch.empty()){ break; }
      w*=ch.size(); Nd[d+1]+=w;
      Opt o=ch[rng()%ch.size()]; int a=o.a,b=o.b,cc=o.c,dd=o.d;
      c.cross[i][0]=a;c.cross[i][1]=b;c.cross[i][2]=cc;c.cross[i][3]=dd;
      rowfor(c,i,o,adj); for(int d2=0;d2<d;d2++) adj[39+d2]=(c.rho[tpos]==2+order[d2]);
      addv(FS,k,adj); addv(FR,k,adj); if(FS.d[k]>0) nzs++; if(FR.d[k]>0) nzr++;
      dx[a]--;dx[b]--;dy[cc]--;dy[dd]--; usedE[a][b]=usedF[cc][dd]=true; kcnt[a][cc]++;kcnt[a][dd]++;kcnt[b][cc]++;kcnt[b][dd]++;
    }
    baseG=keep;
    if(getenv("DUMPD")&&nzs==9){ double mx=0; printf("PIV"); for(int d=0;d<10;d++) if(FS.d[39+d]>0) printf(" %.6f",FS.d[39+d]); printf("\n"); printw(c); }
  }
  for(int d=0;d<=10;d++) Nd[d]/=ndive; frac=0;
}

static void printw(Cfg&c){ printf("WIT"); for(int i=0;i<12;i++)printf(" %d",c.mu[i]);for(int i=0;i<12;i++)printf(" %d",c.nu[i]);for(int i=0;i<12;i++)printf(" %d",c.phi[i]);
  printf(" %d",c.y);for(int i=0;i<12;i++)printf(" %d",c.rho[i]);for(int i=0;i<10;i++)for(int j=0;j<4;j++)printf(" %d",c.cross[i][j]);printf("\n");}

int main(int argc,char**argv){
  string mode=argv[1]; if(getenv("CAP")) CAP=atoi(getenv("CAP"));
  if(mode=="mat"){
    string line; vector<string> rows;
    while(cin>>line){ rows.push_back(line); if(rows.size()==49){
      Fac F[2]; initFac(F[0],0);initFac(F[1],1); bool ok[2]={true,true}; signed char adj[49]; int mn[2]={0,0};
      for(int w=0;w<2;w++){ for(int i=0;i<49&&ok[w];i++){ for(int j=0;j<i;j++) adj[j]=rows[i][j]=='1'; ok[w]=addv(F[w],i,adj);} }
      printf("PSD_s=%d rank_s=%d PSD_r=%d rank_r=%d\n",ok[0],ok[0]?rk(F[0],0,49):-1,ok[1],ok[1]?rk(F[1],0,49):-1); rows.clear(); } }
    return 0; }
  if(mode=="est"){ // est FILE Y NDIVE
    FILE*fp=fopen(argv[2],"r"); int yarg=atoi(argv[3]); int nd=atoi(argv[4]); char buf[4096]; int idx=0;
    while(fgets(buf,sizeof buf,fp)){
      vector<int> v; char*p=buf; while(*p){ char*e; long x=strtol(p,&e,10); if(e==p){p++;continue;} v.push_back((int)x); p=e;}
      if(v.size()<36) continue; int off=v.size()-36; Cfg c; for(int i=0;i<12;i++){c.mu[i]=v[off+i];c.nu[i]=v[off+12+i];c.phi[i]=v[off+24+i];c.phinv[c.phi[i]]=i;}
      idx++; if(!signvalid(c)){printf("pair %d SIGNINVALID\n",idx);continue;}
      c.y=yarg; int ns; if(!prep(c,ns)) continue; double Nd[11],fr; estimate(c,nd,Nd,fr);
      printf("pair %d y %d nsingle %d tested9=%ld zero=%ld  d<1e-2:%ld <0.1:%ld <1:%ld est nodes/depth:",idx,yarg,ns,g_tot,g_zero,g_small[0],g_small[1],g_small[2]); for(int d=0;d<=10;d++) printf(" %.2e",Nd[d]); printf("\n"); fflush(stdout);}
    return 0; }
  // pairs
  FILE*fp=fopen(argv[2],"r"); int yarg=atoi(argv[3]); long lim=atol(argv[4]); char buf[4096];
  int idx=0;
  while(fgets(buf,sizeof buf,fp)){
    vector<int> v; char*p=buf; while(*p){ char*e; long x=strtol(p,&e,10); if(e==p){p++;continue;} v.push_back((int)x); p=e;}
    if(v.size()<36) continue; int off=v.size()-36;
    Cfg c; for(int i=0;i<12;i++){c.mu[i]=v[off+i];c.nu[i]=v[off+12+i];c.phi[i]=v[off+24+i];c.phinv[c.phi[i]]=i;}
    idx++;
    if(!signvalid(c)){printf("pair %d SIGNINVALID\n",idx);continue;}
    for(int y=0;y<12;y++){ if(yarg>=0&&y!=yarg) continue;
      c.y=y; long nr,nu; int dp,ns; long m0=marginal; int r=solve(c,lim,nr,nu,dp,ns);
      if(getenv("NODEAT")){printf("nodeAt:");for(int d=0;d<=10;d++)printf(" %ld",nodeAt[d]);printf("\n");} printf("pair %d y %d %s nsingle %d nrho %ld nodes %ld deepest %d marginal %ld\n",idx,y,r==1?"FEASIBLE":r==0?"INFEASIBLE":"LIMIT",ns,nr,nu,dp,marginal-m0);
      if(r==1) printw(c);
      fflush(stdout);}
  }
}
