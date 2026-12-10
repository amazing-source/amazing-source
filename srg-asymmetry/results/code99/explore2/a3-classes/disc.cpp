// disc class of the pair Gram G = -2(E+ww^T) mod 7 for random sign-valid configs; tally by rank and class.
#include <cstdio>
#include <cstdlib>
#include <random>
#include <algorithm>
#include <map>
#include <cstring>
using namespace std;
static inline int md(int a){a%=7;return a<0?a+7:a;}
static int inv7[7]={0,1,4,5,2,3,6};
static int leg(int a){a=md(a); return (a==1||a==2||a==4)?1:-1;}
// returns rank; disc = product of pivots (class) in *d
int symdiag(int G[24][24],int n,int*d){
  int rank=0; *d=1;
  int act[24]; for(int i=0;i<n;i++)act[i]=1;
  while(true){
    int p=-1; for(int i=0;i<n;i++) if(act[i]&&G[i][i]){p=i;break;}
    if(p<0){ int a=-1,b=-1; for(int i=0;i<n&&a<0;i++) if(act[i]) for(int j=i+1;j<n;j++) if(act[j]&&G[i][j]){a=i;b=j;break;}
      if(a<0)break;
      // replace e_a by e_a+e_b
      for(int j=0;j<n;j++) G[a][j]=md(G[a][j]+G[b][j]);
      for(int j=0;j<n;j++) G[j][a]=md(G[j][a]+G[j][b]);
      p=a; }
    int pv=G[p][p]; *d=md(*d*pv); rank++;
    int iv=inv7[pv];
    for(int i=0;i<n;i++) if(act[i]&&i!=p&&G[i][p]){int f=md(G[i][p]*iv);
      for(int j=0;j<n;j++) G[i][j]=md(G[i][j]-f*G[p][j]);
      for(int j=0;j<n;j++) G[j][i]=md(G[j][i]-f*G[j][p]); }
    act[p]=0;
  }
  return rank;
}
int main(int argc,char**argv){
  bool fromfile=!strcmp(argv[1],"-"); long N=fromfile?800:atol(argv[1]); mt19937_64 rng(fromfile?1:atol(argv[2])); int signfilter=argc>3?atoi(argv[3]):1; if(fromfile) signfilter=0;
  map<pair<int,int>,long> tally; // (rank, leg(disc))
  for(long it=0;it<N;it++){
    int idx[12]; for(int i=0;i<12;i++) idx[i]=i;
    int mu[12],nu[12],phi[12],phinv[12];
    if(fromfile){ for(int i=0;i<12;i++) if(scanf("%d",&mu[i])!=1) return 0; for(int i=0;i<12;i++) scanf("%d",&nu[i]); for(int i=0;i<12;i++) scanf("%d",&phi[i]); } else {
    shuffle(idx,idx+12,rng); for(int e=0;e<6;e++){mu[idx[2*e]]=idx[2*e+1];mu[idx[2*e+1]]=idx[2*e];}
    shuffle(idx,idx+12,rng); for(int e=0;e<6;e++){nu[idx[2*e]]=idx[2*e+1];nu[idx[2*e+1]]=idx[2*e];}
    shuffle(idx,idx+12,rng); for(int i=0;i<12;i++) phi[i]=idx[i]; }
    for(int i=0;i<12;i++) phinv[phi[i]]=i;
    bool neg=false;
    for(int y=0;y<12&&!neg;y++) for(int S=0;S<12;S++){
      int nx,ny; if(S==y){nx=ny=1-(phi[S]==S);} else {nx=2-(S==(y^1))-(mu[S]==y)-(phi[S]==y); ny=2-(S==(y^1))-(nu[S]==y)-(phinv[S]==y);}
      if(nx<0||ny<0){neg=true;break;} }
    for(int S=0;S<12&&!neg;S++) for(int T=0;T<12;T++){ int kt=(phi[S]==T)?1-(S==T):2-(S==T)-(phi[mu[S]]==T)-(phi[S]==nu[T]); if(kt<0){neg=true;break;} }
    if(signfilter&&neg) continue;
    int E[24][24]={{0}};
    for(int P=0;P<12;P++){
      E[P][mu[P]]+=1; E[P][P^1]+=1;                       // M_mu + B
      E[12+P][12+nu[P]]+=1; E[12+P][12+(P^1)]+=1;        // M_nu + B
      E[P][12+phi[P]]+=1; E[12+phi[P]][P]+=1;            // Phi
      E[P][12+P]+=3; E[12+P][P]+=3; E[P][12+(P^1)]+=1; E[12+(P^1)][P]+=1; } // 3I + B
    int G[24][24]; double dummy;
    for(int i=0;i<24;i++)for(int j=0;j<24;j++){int w=(i<12?1:-1)*(j<12?1:-1); G[i][j]=md(-2*(E[i][j]+w));}
    int d; int r=symdiag(G,24,&d);
    tally[{r,leg(d)}]++; if(fromfile) printf("CFG %ld %d %d\n",it,r,leg(d));
  }
  for(auto&kv:tally) printf("rank %d  disc-class %+d : %ld\n",kv.first.first,kv.first.second,kv.second);
}
