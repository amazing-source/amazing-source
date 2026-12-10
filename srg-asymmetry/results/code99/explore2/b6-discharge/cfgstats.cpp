// random uniform (mu,nu,phi); sign-valid filter copied from code99_pair_rankdist.cpp.
// invariants: fm=#{lines at v flat at vx} (mu(P)=P'), fn likewise (nu), fp=#{mu-pairs {P,muP}: nu(phi P)=phi(mu P)} (flat at xx'),
// fix=#{P: phi(P)=P}; transport cycle types of the three transports (partitions of 6 by #lines); c4 inside config.
#include <cstdio>
#include <cstdlib>
#include <random>
#include <algorithm>
#include <map>
#include <vector>
using namespace std;
// cycle type of the union of two perfect matchings m1,m2 on 12 points: sorted cycle lengths in units of m1-edges
static void cyctype(const int*m1,const int*m2,int*cnt){ // cnt[k]=#cycles with k m1-edges
  bool seen[12]={0}; for(int k=0;k<7;k++)cnt[k]=0;
  for(int s=0;s<12;s++) if(!seen[s]){ int k=0,p=s; do{ seen[p]=1; int q=m1[p]; seen[q]=1; k++; p=m2[q]; }while(p!=s); cnt[k]++; }
}
int main(int argc,char**argv){
  long N=atol(argv[1]); mt19937_64 rng(atol(argv[2]));
  long nvalid=0; double sF=0,sfix=0,sfm=0,sfp=0,sS=0,sS2=0,sc4=0;
  map<int,long> hF,hfix,hS; map<long,long> hT; long cF12=0,cfix8=0,cSge0=0,cF0=0,cF0fix0=0;
  long cMu1=0; 
  for(long it=0;it<N;it++){
    int idx[12]; for(int i=0;i<12;i++) idx[i]=i;
    int mu[12],nu[12],phi[12],phinv[12],B[12];
    shuffle(idx,idx+12,rng); for(int e=0;e<6;e++){mu[idx[2*e]]=idx[2*e+1];mu[idx[2*e+1]]=idx[2*e];}
    shuffle(idx,idx+12,rng); for(int e=0;e<6;e++){nu[idx[2*e]]=idx[2*e+1];nu[idx[2*e+1]]=idx[2*e];}
    shuffle(idx,idx+12,rng); for(int i=0;i<12;i++) phi[i]=idx[i];
    for(int i=0;i<12;i++){ phinv[phi[i]]=i; B[i]=i^1; }
    bool neg=false;
    for(int y=0;y<12&&!neg;y++) for(int S=0;S<12;S++){
      int nx,ny; if(S==y){nx=ny=1-(phi[S]==S);} else {nx=2-(S==(y^1))-(mu[S]==y)-(phi[S]==y); ny=2-(S==(y^1))-(nu[S]==y)-(phinv[S]==y);}
      if(nx<0||ny<0){neg=true;break;} }
    for(int S=0;S<12&&!neg;S++) for(int T=0;T<12;T++){ int kt=(phi[S]==T)?1-(S==T):2-(S==T)-(phi[mu[S]]==T)-(phi[S]==nu[T]); if(kt<0){neg=true;break;} }
    if(neg) continue; nvalid++;
    int fm=0,fn=0,fp=0,fix=0;
    for(int P=0;P<12;P+=2){ if(mu[P]==(P^1)) fm++; if(nu[P]==(P^1)) fn++; }
    for(int P=0;P<12;P++){ if(phi[P]==P) fix++; }
    for(int P=0;P<12;P++) if(P<mu[P] && nu[phi[P]]==phi[mu[P]]) fp++;
    int F=fm+fn+fp; int S=3*fix-2*F;
    // c4 inside config (non-induced count = induced): 36 + #{P:phi mu P=P}+#{P: phi P=nu P}... computed by brute force below
    sF+=F; sfix+=fix; sfm+=fm; sfp+=fp; sS+=S; sS2+=(double)S*S; hF[F]++; hfix[fix]++; hS[S]++;
    if(F>=12)cF12++; if(fix>=8)cfix8++; if(S>=0)cSge0++; if(F==0)cF0++; if(F==0&&fix==0)cF0fix0++;
    // transport cycle types: mu with B, nu with B, and phi-transport: matchings phi*mu*phi^-1 ... on x' side: pair nu with phi(mu-matching)
    int cm[7],cn_[7],cp[7]; cyctype(mu,B,cm); cyctype(nu,B,cn_);
    int mup[12]; for(int P=0;P<12;P++) mup[phi[P]]=phi[mu[P]]; // phi mu phi^-1 acts on x'-star points
    cyctype(mup,nu,cp);
    long key=0; for(int k=1;k<=6;k++) key=key*7+cm[k]; // type of vx transport only
    hT[key]++;
    if(cm[1]==0&&cn_[1]==0&&cp[1]==0) cMu1++;
  }
  printf("valid %ld of %ld (%.4f)\n",nvalid,N,(double)nvalid/N);
  printf("mean F=%.4f  mean fm=%.4f mean fp=%.4f  mean fix=%.4f  mean S=3fix-2F = %.4f  sd S=%.3f\n",sF/nvalid,sfm/nvalid,sfp/nvalid,sfix/nvalid,sS/nvalid,sqrt(sS2/nvalid-(sS/nvalid)*(sS/nvalid)));
  printf("P(F>=12)=%.3e  P(fix>=8)=%.3e  P(S>=0)=%.4f  P(F=0)=%.4f  P(F=0&fix=0)=%.4f  P(no flat transport at all)=%.4f\n",(double)cF12/nvalid,(double)cfix8/nvalid,(double)cSge0/nvalid,(double)cF0/nvalid,(double)cF0fix0/nvalid,(double)cMu1/nvalid);
  printf("F hist:"); for(auto&kv:hF) printf(" %d:%.2e",kv.first,(double)kv.second/nvalid); printf("\nfix hist:"); for(auto&kv:hfix) printf(" %d:%.2e",kv.first,(double)kv.second/nvalid); printf("\n");
  // transport type distribution of vx
  printf("vx transport type counts (multiplicities of cycle sizes 1..6):\n"); for(auto&kv:hT){ long k=kv.first; int c[7]; for(int j=6;j>=1;j--){c[j]=k%7;k/=7;} printf("  "); for(int j=1;j<=6;j++) for(int t=0;t<c[j];t++) printf("%d",j); printf(": %.4f\n",(double)kv.second/nvalid);} 
}
