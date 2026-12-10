// distribution of k = dim(sum-zero ker E) = 22 - rank for uniformly random (mu, nu, phi), and SIGN-validity.
// Usage: ./rankdist N seed            (distribution)
//        ./rankdist N seed k out     (print the sign-valid configurations with that k as "mu nu phi")
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <random>
#include <algorithm>
#include <map>
using namespace std;
static int inv7[7] = {0,1,4,5,2,3,6};
static inline int md(int a){a%=7;return a<0?a+7:a;}
int rank7(int M[26][24], int rows){
  int r=0; for(int c=0;c<24&&r<rows;c++){int pv=-1;for(int i=r;i<rows;i++) if(M[i][c]){pv=i;break;} if(pv<0)continue;
    if(pv!=r) for(int j=0;j<24;j++) swap(M[r][j],M[pv][j]);
    int iv=inv7[M[r][c]]; for(int j=0;j<24;j++) M[r][j]=M[r][j]*iv%7;
    for(int i=0;i<rows;i++) if(i!=r&&M[i][c]){int f=M[i][c]; for(int j=0;j<24;j++) M[i][j]=md(M[i][j]-f*M[r][j]);}
    r++;} return r;}
int main(int argc,char**argv){
  long N=atol(argv[1]); mt19937_64 rng(atol(argv[2]));
  map<int,long> kd, kdsign;
  for(long it=0;it<N;it++){
    int idx[12]; for(int i=0;i<12;i++) idx[i]=i;
    int mu[12],nu[12],phi[12],phinv[12];
    shuffle(idx,idx+12,rng); for(int e=0;e<6;e++){mu[idx[2*e]]=idx[2*e+1];mu[idx[2*e+1]]=idx[2*e];}
    shuffle(idx,idx+12,rng); for(int e=0;e<6;e++){nu[idx[2*e]]=idx[2*e+1];nu[idx[2*e+1]]=idx[2*e];}
    shuffle(idx,idx+12,rng); for(int i=0;i<12;i++) phi[i]=idx[i];
    for(int i=0;i<12;i++) phinv[phi[i]]=i;
    int M[26][24]={{0}};
    for(int P=0;P<12;P++){ M[2*P][mu[P]]+=1; M[2*P][P^1]+=1; M[2*P][12+phi[P]]+=1; M[2*P][12+P]+=3; M[2*P][12+(P^1)]+=1;
      M[2*P+1][12+nu[P]]+=1; M[2*P+1][12+(P^1)]+=1; M[2*P+1][phinv[P]]+=1; M[2*P+1][P]+=3; M[2*P+1][P^1]+=1; }
    for(int j=0;j<12;j++){M[24][j]=1;M[25][12+j]=1;}
    for(int i=0;i<26;i++) for(int j=0;j<24;j++) M[i][j]%=7;
    int k=24-rank7(M,26);
    bool neg=false;
    for(int y=0;y<12&&!neg;y++) for(int S=0;S<12;S++){
      int nx,ny; if(S==y){nx=ny=1-(phi[S]==S);} else {nx=2-(S==(y^1))-(mu[S]==y)-(phi[S]==y); ny=2-(S==(y^1))-(nu[S]==y)-(phinv[S]==y);}
      if(nx<0||ny<0){neg=true;break;} }
    for(int S=0;S<12&&!neg;S++) for(int T=0;T<12;T++){ int kt=(phi[S]==T)?1-(S==T):2-(S==T)-(phi[mu[S]]==T)-(phi[S]==nu[T]); if(kt<0){neg=true;break;} }
    kd[k]++; if(!neg) kdsign[k]++;
    if(!neg && k==atoi(argv[3]) && argc>4){ for(int i=0;i<12;i++) printf("%d ",mu[i]); for(int i=0;i<12;i++) printf("%d ",nu[i]); for(int i=0;i<12;i++) printf("%d ",phi[i]); printf("\n"); }
  }
  if(argc>4) return 0; printf("random configurations: %ld\n",N);
  for(auto&kv:kd) printf("k=%d (rank %d): %ld  frac %.3e   sign-valid %ld\n",kv.first,22-kv.first,kv.second,(double)kv.second/N,kdsign[kv.first]);
}
