#include "triple.h"
#include <map>
int main(int argc,char**argv){
  long N=atol(argv[1]);mt19937_64 rng(atol(argv[2]));map<int,long> dist;long got=0,tried=0,hok=0;
  Comp cp;
  while(got<N&&tried<N*200){tried++;Cfg c;randpair(rng,c.mu,c.nu,c.phi);if(!signvalid(c.mu,c.nu,c.phi))continue;c.y=rng()%12;
    if(!cp.run(&c,&rng,20000))continue;got++;if(hcheck(c))hok++;
    int G[34][34];gram(c,G);int r=rank7n(G,34);dist[r]++;
    if(argc>3&&r<=atoi(argv[3])){for(int i=0;i<12;i++)printf("%d ",c.mu[i]);for(int i=0;i<12;i++)printf("%d ",c.nu[i]);for(int i=0;i<12;i++)printf("%d ",c.phi[i]);printf("y%d\n",c.y);}
  }
  fprintf(stderr,"tried %ld got %ld hcheck-ok %ld\n",tried,got,hok);
  for(auto&kv:dist)fprintf(stderr,"rank %d: %ld\n",kv.first,kv.second);
}
