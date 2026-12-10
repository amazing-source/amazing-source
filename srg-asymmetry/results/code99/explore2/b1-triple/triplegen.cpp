#include <array>
#include <functional>
// Random LEGAL triple configurations (line pair + star X_y) -- see triple.py for the file format.
// Usage: ./triplegen N seed [mode]    mode 0: print stats lines "pairrank triplerank pairblocks tag"
//                                      mode 1: print configs (89 ints) followed by "# pairrank triplerank"
// Legal = pair sign-valid (Lemma 10.5 counts >=0), y=point 0, rho consistent with phi(y)=y, cross options satisfy
// exact degree counts N_x(y,S), N_x'(y,T), pair/K-count bounds, lambda/mu <=1/2 inside S, exactness at v,x,x',y.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <random>
#include <algorithm>
#include <cstring>
#include <cmath>
#include <cstdint>
using namespace std;
typedef unsigned long long u64;
static int inv7[7]={0,1,4,5,2,3,6};
static inline int md(int a){a%=7;return a<0?a+7:a;}
mt19937_64 rng;
int rnd(int n){return (int)(rng()%n);}
// point labels: -1 x, -2 x'
static inline void ptl(int p,int&l,int&s){ if(p>=0){l=p/2+1;s=p%2;} else {l=0;s=-p-1;} }
static int pval(int a1,int a2,int b1,int b2){ int A[2]={a1,a2},B[2]={b1,b2}; int s=4;
  for(int i=0;i<2;i++)for(int j=0;j<2;j++){int l1,s1,l2,s2;ptl(A[i],l1,s1);ptl(B[j],l2,s2); if(l1==l2) s+=4+2*((s1==0?1:-1)*(s2==0?1:-1));}
  return md(s);}
int rankmod7(int*M,int rows,int cols){ // M row-major rows x cols ; destroys
  int r=0; for(int c=0;c<cols&&r<rows;c++){int pv=-1;for(int i=r;i<rows;i++) if(M[i*cols+c]){pv=i;break;} if(pv<0)continue;
    if(pv!=r) for(int j=0;j<cols;j++) swap(M[r*cols+j],M[pv*cols+j]);
    int iv=inv7[M[r*cols+c]]; for(int j=0;j<cols;j++) M[r*cols+j]=M[r*cols+j]*iv%7;
    for(int i=0;i<rows;i++) if(i!=r&&M[i*cols+c]){int f=M[i*cols+c]; for(int j=0;j<cols;j++) M[i*cols+j]=md(M[i*cols+j]-f*M[r*cols+j]);}
    r++;} return r;}
struct Cfg{ int mu[12],nu[12],phi[12],phinv[12]; int y; int rho[12]; int cross[10][4]; int Ql[10]; };
int Nx[12][12],Ny[12][12],Kt[12][12];
bool signvalid(Cfg&c){
  for(int y=0;y<12;y++)for(int S=0;S<12;S++){
    if(S==y){Nx[y][S]=Ny[y][S]=1-(c.phi[S]==S);}
    else{Nx[y][S]=2-(S==(y^1))-(c.mu[S]==y)-(c.phi[S]==y);Ny[y][S]=2-(S==(y^1))-(c.nu[S]==y)-(c.phinv[S]==y);}
    if(Nx[y][S]<0||Ny[y][S]<0) return false;}
  for(int S=0;S<12;S++)for(int T=0;T<12;T++){Kt[S][T]=(c.phi[S]==T)?1-(S==T):2-(S==T)-(c.phi[c.mu[S]]==T)-(c.phi[S]==c.nu[T]); if(Kt[S][T]<0) return false;}
  return true;}
// ---- graph on 49 vertices for legality
const int NV=49; // 0=v,1=x,2=x',3..14 points,15..48 verts
static inline int pidx(int p){return p==-1?1:p==-2?2:3+p;}
struct Graph{ u64 adj[NV]; };
void addedge(Graph&g,int a,int b){g.adj[a]|=1ULL<<b;g.adj[b]|=1ULL<<a;}
// vertex labels
int lab[34][2];
void build_graph(Cfg&c,Graph&g){
  memset(&g,0,sizeof g);
  for(int p=0;p<14;p++) addedge(g,0,1+p);
  addedge(g,1,2); for(int P=0;P<12;P+=2) addedge(g,3+P,3+P+1);
  for(int k=0;k<34;k++){addedge(g,15+k,pidx(lab[k][0]));addedge(g,15+k,pidx(lab[k][1]));}
  for(int P=0;P<12;P++){addedge(g,15+P,15+c.mu[P]);addedge(g,27+P,27+c.nu[P]);addedge(g,15+P,27+c.phi[P]);}
  auto idx=[&](int t){return t==0?c.y:t==1?12+c.y:24+t-2;};
  for(int t=0;t<12;t++) addedge(g,15+idx(t),15+idx(c.rho[t]));
  for(int i=0;i<10;i++){addedge(g,39+i,15+c.cross[i][0]);addedge(g,39+i,15+c.cross[i][1]);addedge(g,39+i,27+c.cross[i][2]);addedge(g,39+i,27+c.cross[i][3]);}
}
bool legal_graph(Cfg&c){
  Graph g; build_graph(c,g);
  int full[4]={0,1,2,pidx(c.y)};
  for(int a=0;a<NV;a++){ if(__builtin_popcountll(g.adj[a])>14) return false; }
  for(int a=0;a<NV;a++)for(int b=a+1;b<NV;b++){
    int cn=__builtin_popcountll(g.adj[a]&g.adj[b]); int adj=(g.adj[a]>>b)&1; int lim=adj?1:2;
    if(cn>lim) return false;
    bool fa=false; for(int k=0;k<4;k++) if(a==full[k]||b==full[k]) fa=true;
    if(fa&&cn!=lim) return false;}
  for(int k=0;k<4;k++) if(__builtin_popcountll(g.adj[full[k]])!=14) return false;
  return true;}
bool L1partial(Cfg&c,int d,int*order){
  Graph g; memset(&g,0,sizeof g);
  for(int p=0;p<14;p++) addedge(g,0,1+p);
  addedge(g,1,2); for(int P=0;P<12;P+=2) addedge(g,3+P,3+P+1);
  for(int k=0;k<34;k++){addedge(g,15+k,pidx(lab[k][0]));addedge(g,15+k,pidx(lab[k][1]));}
  for(int P=0;P<12;P++){addedge(g,15+P,15+c.mu[P]);addedge(g,27+P,27+c.nu[P]);addedge(g,15+P,27+c.phi[P]);}
  auto idx=[&](int t){return t==0?c.y:t==1?12+c.y:24+t-2;};
  for(int t=0;t<12;t++) addedge(g,15+idx(t),15+idx(c.rho[t]));
  for(int q=0;q<d;q++){int i=order[q];addedge(g,39+i,15+c.cross[i][0]);addedge(g,39+i,15+c.cross[i][1]);addedge(g,39+i,27+c.cross[i][2]);addedge(g,39+i,27+c.cross[i][3]);}
  for(int a=0;a<NV;a++) if(__builtin_popcountll(g.adj[a])>14) return false;
  for(int a=0;a<NV;a++)for(int b=a+1;b<NV;b++){int cn=__builtin_popcountll(g.adj[a]&g.adj[b]);int adj=(g.adj[a]>>b)&1; if(cn>(adj?1:2)) return false;}
  return true;}
// ---- cross-structure DFS
long nodes; long nodelimit=20000;
int dx[12],dy[12]; // remaining demands
bool usedE[12][12],usedF[12][12]; int kcnt[12][12];
int order[10]; int rhoq[12];
bool dfs(Cfg&c,int d){
  if(++nodes>nodelimit) return false;
  if(d==10){ for(int S=0;S<12;S++) if(dx[S]||dy[S]) return false; return true;}
  int i=order[d]; int Q=c.Ql[i]; int tpos=2+i; // T index of Q
  bool needEy = (c.rho[0]==tpos), needFy=(c.rho[1]==tpos);
  // candidate e pairs
  vector<pair<int,int>> ce,cf;
  for(int a=0;a<12;a++)for(int b=a+1;b<12;b++){
    if(c.mu[a]==b) continue; if(dx[a]<=0||dx[b]<=0) continue; if(usedE[a][b]) continue;
    if(Nx[Q][a]<=0||Nx[Q][b]<=0) continue;
    bool hy=(a==c.y||b==c.y); if(hy!=needEy) continue; ce.push_back({a,b});}
  for(int a=0;a<12;a++)for(int b=a+1;b<12;b++){
    if(c.nu[a]==b) continue; if(dy[a]<=0||dy[b]<=0) continue; if(usedF[a][b]) continue;
    if(Ny[Q][a]<=0||Ny[Q][b]<=0) continue;
    bool hy=(a==c.y||b==c.y); if(hy!=needFy) continue; cf.push_back({a,b});}
  for(int k=(int)ce.size()-1;k>0;k--) swap(ce[k],ce[rnd(k+1)]);
  for(int k=(int)cf.size()-1;k>0;k--) swap(cf[k],cf[rnd(k+1)]);
  for(auto&e:ce) for(auto&f:cf){
    int S[2]={e.first,e.second},T[2]={f.first,f.second}; bool ok=true;
    for(int s=0;s<2&&ok;s++)for(int t=0;t<2;t++){ if(Kt[S[s]][T[t]]<=0||kcnt[S[s]][T[t]]+1>Kt[S[s]][T[t]]){ok=false;break;} }
    if(!ok) continue;
    // Y-Y constraints with earlier Y
    for(int d2=0;d2<d&&ok;d2++){ int j=order[d2]; int Q2=c.Ql[j];
      int ie=0,jf=0; for(int s=0;s<2;s++)for(int s2=0;s2<2;s2++){ if(S[s]==c.cross[j][s2]) ie++; if(T[s]==c.cross[j][2+s2]) jf++; }
      bool adjy = (c.rho[tpos]==2+j);
      if(adjy? (ie+jf>0):(ie+jf>1)) ok=false; (void)Q2; }
    if(!ok) continue;
    c.cross[i][0]=S[0];c.cross[i][1]=S[1];c.cross[i][2]=T[0];c.cross[i][3]=T[1];
    dx[S[0]]--;dx[S[1]]--;dy[T[0]]--;dy[T[1]]--; usedE[S[0]][S[1]]=usedF[T[0]][T[1]]=true;
    for(int s=0;s<2;s++)for(int t=0;t<2;t++) kcnt[S[s]][T[t]]++;
    bool r=L1partial(c,d+1,order)&&dfs(c,d+1);
    if(r) return true;
    dx[S[0]]++;dx[S[1]]++;dy[T[0]]++;dy[T[1]]++; usedE[S[0]][S[1]]=usedF[T[0]][T[1]]=false;
    for(int s=0;s<2;s++)for(int t=0;t<2;t++) kcnt[S[s]][T[t]]--;
    if(nodes>nodelimit) return false;
  }
  return false;}

// Knuth estimator of the number of cross structures for a fixed (pair, rho)
double knuth(Cfg&c){
  for(int S=0;S<12;S++){dx[S]=Nx[c.y][S];dy[S]=Ny[c.y][S];}
  memset(usedE,0,sizeof usedE);memset(usedF,0,sizeof usedF);memset(kcnt,0,sizeof kcnt);
  for(int i=0;i<10;i++)order[i]=i;
  double w=1;
  for(int d=0;d<10;d++){
    int i=order[d];int Q=c.Ql[i];int tpos=2+i;bool needEy=(c.rho[0]==tpos),needFy=(c.rho[1]==tpos);
    vector<array<int,4>> ch;
    for(int a=0;a<12;a++)for(int b=a+1;b<12;b++){ if(c.mu[a]==b||dx[a]<=0||dx[b]<=0||usedE[a][b]||Nx[Q][a]<=0||Nx[Q][b]<=0) continue; if(((a==c.y)||(b==c.y))!=needEy) continue;
      for(int a2=0;a2<12;a2++)for(int b2=a2+1;b2<12;b2++){ if(c.nu[a2]==b2||dy[a2]<=0||dy[b2]<=0||usedF[a2][b2]||Ny[Q][a2]<=0||Ny[Q][b2]<=0) continue; if(((a2==c.y)||(b2==c.y))!=needFy) continue;
        int S[2]={a,b},T[2]={a2,b2}; bool ok=true;
        for(int s=0;s<2&&ok;s++)for(int t=0;t<2;t++) if(Kt[S[s]][T[t]]<=0||kcnt[S[s]][T[t]]+1>Kt[S[s]][T[t]]){ok=false;break;}
        if(!ok) continue;
        for(int d2=0;d2<d&&ok;d2++){int j=order[d2];int ie=0,jf=0;for(int s=0;s<2;s++)for(int s2=0;s2<2;s2++){if(S[s]==c.cross[j][s2])ie++;if(T[s]==c.cross[j][2+s2])jf++;}
          bool adjy=(c.rho[tpos]==2+j); if(adjy?(ie+jf>0):(ie+jf>1)) ok=false;}
        if(!ok) continue;
        c.cross[i][0]=a;c.cross[i][1]=b;c.cross[i][2]=a2;c.cross[i][3]=b2;
        if(!L1partial(c,d+1,order)) continue;
        ch.push_back({a,b,a2,b2});}}
    if(ch.empty()) return 0;
    w*=ch.size(); auto&p=ch[rnd(ch.size())];
    c.cross[i][0]=p[0];c.cross[i][1]=p[1];c.cross[i][2]=p[2];c.cross[i][3]=p[3];
    dx[p[0]]--;dx[p[1]]--;dy[p[2]]--;dy[p[3]]--;usedE[p[0]][p[1]]=usedF[p[2]][p[3]]=true;
    for(int s=0;s<2;s++)for(int t=0;t<2;t++) kcnt[(s?p[1]:p[0])][(t?p[3]:p[2])]++;
  }
  for(int S=0;S<12;S++) if(dx[S]||dy[S]) return 0;
  return w;}
void randmatch(int*m,vector<int> pts){ for(int k=(int)pts.size()-1;k>0;k--) swap(pts[k],pts[rnd(k+1)]); for(size_t k=0;k<pts.size();k+=2){m[pts[k]]=pts[k+1];m[pts[k+1]]=pts[k];} }
int rankPair(Cfg&c,int*Gout){ // returns triple rank, writes pair rank to Gout[0]
  int G[34*34]; int A[34][34]; memset(A,0,sizeof A);
  Graph g; build_graph(c,g);
  for(int a=0;a<34;a++)for(int b=0;b<34;b++) A[a][b]=(g.adj[15+a]>>(15+b))&1;
  for(int i=0;i<34;i++)for(int j=0;j<34;j++) G[i*34+j]=(i==j)?5:md(1-2*A[i][j]-pval(lab[i][0],lab[i][1],lab[j][0],lab[j][1]));
  int GP[24*24]; for(int i=0;i<24;i++)for(int j=0;j<24;j++) GP[i*24+j]=G[i*34+j];
  Gout[0]=rankmod7(GP,24,24);
  return rankmod7(G,34,34);}
int blocks(Cfg&c){ int par[12]; for(int i=0;i<12;i++)par[i]=i;
  auto find=[&](int a){while(par[a]!=a)a=par[a]=par[par[a]];return a;};
  auto un=[&](int a,int b){par[find(a)]=find(b);};
  for(int P=0;P<12;P++){un(P,c.mu[P]);un(P,c.nu[P]);un(P,c.phi[P]);un(P,P^1);} int n=0;for(int i=0;i<12;i++) if(find(i)==i) n++; return n;}
#include <functional>
#include <array>
int main(int argc,char**argv){
  long N=atol(argv[1]); rng.seed(atol(argv[2])); int mode=argc>3?atoi(argv[3]):0;

  if(mode==2){ double sum=0,sum2=0; long n=0; double sumnz=0; long nnz=0;
    for(long it=0;it<N;it++){
      Cfg c; int idx[12]; for(int i=0;i<12;i++)idx[i]=i;
      shuffle(idx,idx+12,rng); for(int e=0;e<6;e++){c.mu[idx[2*e]]=idx[2*e+1];c.mu[idx[2*e+1]]=idx[2*e];}
      shuffle(idx,idx+12,rng); for(int e=0;e<6;e++){c.nu[idx[2*e]]=idx[2*e+1];c.nu[idx[2*e+1]]=idx[2*e];}
      shuffle(idx,idx+12,rng); for(int i=0;i<12;i++){c.phi[i]=idx[i];c.phinv[idx[i]]=i;}
      double X=0;
      if(signvalid(c)){ c.y=0; int k=0; for(int p=0;p<12;p++) if(p/2!=0) c.Ql[k++]=p;
        for(int P=0;P<12;P++){lab[P][0]=-1;lab[P][1]=P;lab[12+P][0]=-2;lab[12+P][1]=P;}
        for(int i=0;i<10;i++){lab[24+i][0]=c.y;lab[24+i][1]=c.Ql[i];}
        double nrho; if(c.phi[0]==0){c.rho[0]=1;c.rho[1]=0;vector<int> r;for(int t=2;t<12;t++)r.push_back(t);randmatch(c.rho,r);nrho=945;}
        else{int a=2+rnd(10),b;do{b=2+rnd(10);}while(b==a);c.rho[0]=a;c.rho[a]=0;c.rho[1]=b;c.rho[b]=1;vector<int> r;for(int t=2;t<12;t++)if(t!=a&&t!=b)r.push_back(t);randmatch(c.rho,r);nrho=10*9*105;}
        X=nrho*knuth(c);}
      sum+=X;sum2+=X*X;n++;}
    double m=sum/n; printf("E[X]=%.6e  stderr %.3e  (X = signvalid*#rho*#cross, y=0)\n",m,sqrt((sum2/n-m*m)/n));
    return 0;}
  if(mode==3){ // pairs from stdin: 36 ints per line, y=0 assumed; N triples per pair
    char buf[4096]; int pidx=0;
    while(fgets(buf,sizeof buf,stdin)){
      Cfg c; int v[36]; char*p=buf; int cnt=0; while(cnt<36){char*e; long x=strtol(p,&e,10); if(e==p) break; v[cnt++]=(int)x; p=e;} if(cnt<36) continue;
      for(int i=0;i<12;i++){c.mu[i]=v[i];c.nu[i]=v[12+i];c.phi[i]=v[24+i];c.phinv[c.phi[i]]=i;}
      pidx++; if(!signvalid(c)){printf("pair %d SIGN\n",pidx);continue;}
      c.y=0; int k=0; for(int q=0;q<12;q++) if(q/2!=0) c.Ql[k++]=q;
      for(int P=0;P<12;P++){lab[P][0]=-1;lab[P][1]=P;lab[12+P][0]=-2;lab[12+P][1]=P;}
      for(int i=0;i<10;i++){lab[24+i][0]=c.y;lab[24+i][1]=c.Ql[i];}
      int got=0;
      for(int att=0;att<2000&&got<N;att++){
        if(c.phi[0]==0){ c.rho[0]=1;c.rho[1]=0; vector<int> r; for(int t=2;t<12;t++) r.push_back(t); randmatch(c.rho,r);} 
        else { int a=2+rnd(10),b; do{b=2+rnd(10);}while(b==a); c.rho[0]=a;c.rho[a]=0;c.rho[1]=b;c.rho[b]=1; vector<int> r; for(int t=2;t<12;t++) if(t!=a&&t!=b) r.push_back(t); randmatch(c.rho,r);} 
        for(int S=0;S<12;S++){dx[S]=Nx[c.y][S];dy[S]=Ny[c.y][S];}
        memset(usedE,0,sizeof usedE);memset(usedF,0,sizeof usedF);memset(kcnt,0,sizeof kcnt);
        for(int i=0;i<10;i++)order[i]=i; shuffle(order,order+10,rng); nodes=0;
        if(!dfs(c,0)) continue; if(!legal_graph(c)) continue;
        int pr; int tr=rankPair(c,&pr); got++; printf("pair %d %d %d %d\n",pidx,pr,tr,blocks(c)); }
      if(!got) printf("pair %d NOCROSS\n",pidx);
    }
    return 0; }
  long tries=0,pairfail=0,dfsfail=0,legalfail=0,okc=0;
  while(okc<N){
    tries++;
    Cfg c; int idx[12];
    for(int i=0;i<12;i++)idx[i]=i;
    shuffle(idx,idx+12,rng); for(int e=0;e<6;e++){c.mu[idx[2*e]]=idx[2*e+1];c.mu[idx[2*e+1]]=idx[2*e];}
    shuffle(idx,idx+12,rng); for(int e=0;e<6;e++){c.nu[idx[2*e]]=idx[2*e+1];c.nu[idx[2*e+1]]=idx[2*e];}
    shuffle(idx,idx+12,rng); for(int i=0;i<12;i++){c.phi[i]=idx[i];c.phinv[idx[i]]=i;}
    if(!signvalid(c)){pairfail++;continue;}
    c.y=0; int k=0; for(int p=0;p<12;p++) if(p/2!=0) c.Ql[k++]=p;
    // rho on T indices 0=x,1=x',2..11
    if(c.phi[0]==0){ c.rho[0]=1;c.rho[1]=0; vector<int> r; for(int t=2;t<12;t++) r.push_back(t); randmatch(c.rho,r);} 
    else { // x partner and x' partner in 2..11, distinct, rest matched
      int a=2+rnd(10),b; do{b=2+rnd(10);}while(b==a); c.rho[0]=a;c.rho[a]=0;c.rho[1]=b;c.rho[b]=1; vector<int> r; for(int t=2;t<12;t++) if(t!=a&&t!=b) r.push_back(t); randmatch(c.rho,r);} 
    // labels
    for(int P=0;P<12;P++){lab[P][0]=-1;lab[P][1]=P;lab[12+P][0]=-2;lab[12+P][1]=P;}
    for(int i=0;i<10;i++){lab[24+i][0]=c.y;lab[24+i][1]=c.Ql[i];}
    // demands
    for(int S=0;S<12;S++){dx[S]=Nx[c.y][S];dy[S]=Ny[c.y][S];}
    // y in demand handled via needEy: dx[y] =1 iff rho(x)!=x'
    memset(usedE,0,sizeof usedE);memset(usedF,0,sizeof usedF);memset(kcnt,0,sizeof kcnt);
    for(int i=0;i<10;i++)order[i]=i; shuffle(order,order+10,rng);
    nodes=0;
    if(!dfs(c,0)){dfsfail++;continue;}
    if(!legal_graph(c)){legalfail++;continue;}
    int pr; int tr=rankPair(c,&pr);
    okc++;
    if(mode==1){
      for(int i=0;i<12;i++)printf("%d ",c.mu[i]);for(int i=0;i<12;i++)printf("%d ",c.nu[i]);for(int i=0;i<12;i++)printf("%d ",c.phi[i]);
      printf("%d ",c.y);for(int i=0;i<12;i++)printf("%d ",c.rho[i]);for(int i=0;i<10;i++)for(int j=0;j<4;j++)printf("%d ",c.cross[i][j]);
      printf("# %d %d %d\n",pr,tr,blocks(c));
    } else printf("%d %d %d\n",pr,tr,blocks(c));
  }
  fprintf(stderr,"tries %ld pairfail %ld dfsfail %ld legalfail %ld ok %ld\n",tries,pairfail,dfsfail,legalfail,okc);
}
