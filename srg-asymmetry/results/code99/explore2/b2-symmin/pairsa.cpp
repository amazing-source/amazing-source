// SA for low-rank sign-valid line pairs; then sample triple completions and tabulate rank(T)
#include "triple.h"
#include <map>
static int pairrank(const int*mu,const int*nu,const int*phi){
  Cfg c;memcpy(c.mu,mu,48);memcpy(c.nu,nu,48);memcpy(c.phi,phi,48);c.y=0;
  int G[34][34];memset(G,0,sizeof G);
  int A[24][24];memset(A,0,sizeof A);
  for(int P=0;P<12;P++){A[P][mu[P]]=1;A[12+P][12+nu[P]]=1;A[P][12+phi[P]]=A[12+phi[P]][P]=1;}
  int L[24][2][2];for(int v=0;v<24;v++){if(v<12){L[v][0][0]=0;L[v][0][1]=0;L[v][1][0]=v/2+1;L[v][1][1]=v%2;}else{int P=v-12;L[v][0][0]=0;L[v][0][1]=1;L[v][1][0]=P/2+1;L[v][1][1]=P%2;}}
  for(int i=0;i<24;i++)for(int j=0;j<24;j++)G[i][j]=i==j?5:md(1-2*A[i][j]-pval(L[i],L[j]));
  return rank7n(G,24);
}
int main(int argc,char**argv){
  int target=atoi(argv[1]);long steps=atol(argv[2]);mt19937_64 rng(atol(argv[3]));int ncomp=atoi(argv[4]);
  int mu[12],nu[12],phi[12];
  map<pair<int,int>,long> tab; long nconf=0; Comp cp;
  while(true){
   do{randpair(rng,mu,nu,phi);}while(!signvalid(mu,nu,phi));
   int cur=pairrank(mu,nu,phi);double T=1.0;
   for(long s=0;s<steps&&cur>target;s++){
     int m2[12],n2[12],p2[12];memcpy(m2,mu,48);memcpy(n2,nu,48);memcpy(p2,phi,48);
     int t=rng()%3;
     if(t==2){int a=rng()%12,b=rng()%12;if(a==b)continue;swap(p2[a],p2[b]);}
     else{int*m=t==0?m2:n2;int a=rng()%12,b=rng()%12;if(a==b||m[a]==b)continue;int a2=m[a],b2=m[b];m[a]=b;m[b]=a;m[a2]=b2;m[b2]=a2;}
     if(!signvalid(m2,n2,p2))continue;
     int r=pairrank(m2,n2,p2);
     if(r<=cur||exp((cur-r)/T)>(rng()%1000000)/1e6){memcpy(mu,m2,48);memcpy(nu,n2,48);memcpy(phi,p2,48);cur=r;}
   }
   if(cur>target)continue;
   nconf++;
   int got=0;
   for(int y=0;y<12;y++)for(int it=0;it<ncomp;it++){Cfg c;memcpy(c.mu,mu,48);memcpy(c.nu,nu,48);memcpy(c.phi,phi,48);c.y=y;
      if(!cp.run(&c,&rng,5000))continue;int G[34][34];gram(c,G);tab[{cur,rank7n(G,34)}]++;got++;}
   printf("pair rank %d: ",cur);for(int i=0;i<12;i++)printf("%d ",mu[i]);for(int i=0;i<12;i++)printf("%d ",nu[i]);for(int i=0;i<12;i++)printf("%d ",phi[i]);printf(" completions %d\n",got);fflush(stdout);
   if(nconf>=atoi(argv[5]))break;
  }
  for(auto&kv:tab)printf("pairrank %d triplerank %d: %ld\n",kv.first.first,kv.first.second,kv.second);
}
