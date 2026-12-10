// Enumerate/sample line-pair configs invariant under g=(sigma,tau); tabulate pair rank, and triple rank of random completions.
#include "triple.h"
#include <map>
#include <set>
static int pairrank(const int*mu,const int*nu,const int*phi){
  int G[34][34];memset(G,0,sizeof G);int A[24][24];memset(A,0,sizeof A);
  for(int P=0;P<12;P++){A[P][mu[P]]=1;A[12+P][12+nu[P]]=1;A[P][12+phi[P]]=A[12+phi[P]][P]=1;}
  int L[24][2][2];for(int v=0;v<24;v++){if(v<12){L[v][0][0]=0;L[v][0][1]=0;L[v][1][0]=v/2+1;L[v][1][1]=v%2;}else{int P=v-12;L[v][0][0]=0;L[v][0][1]=1;L[v][1][0]=P/2+1;L[v][1][1]=P%2;}}
  for(int i=0;i<24;i++)for(int j=0;j<24;j++)G[i][j]=i==j?5:md(1-2*A[i][j]-pval(L[i],L[j]));
  return rank7n(G,24);}
mt19937_64 rng;
int gv[24]; int smate[24],cmate[24]; long emitted,cap,nodes; 
struct Rec{int r;int mu[12],nu[12],phi[12];};
vector<Rec> found;
bool addEdge(int a,int b,vector<array<int,3>>&undo){ // closure under g
  int x=a,y=b;
  do{ bool same=(x<12)==(y<12); int*m=same?smate:cmate;
    if(same){ if(m[x]==y&&m[y]==x){} else if(m[x]!=-1||m[y]!=-1||x==y) return false; else {m[x]=y;m[y]=x;undo.push_back({x,y,0});} }
    else { if(m[x]==y&&m[y]==x){} else if(m[x]!=-1||m[y]!=-1) return false; else {m[x]=y;m[y]=x;undo.push_back({x,y,1});} }
    x=gv[x];y=gv[y];
  }while(!(x==a&&y==b)&&!(x==b&&y==a));
  return true;}
void undoAll(vector<array<int,3>>&u){for(auto&e:u){int*m=e[2]?cmate:smate;m[e[0]]=-1;m[e[1]]=-1;}}
void emit(){
  int mu[12],nu[12],phi[12];
  for(int P=0;P<12;P++){mu[P]=smate[P];nu[P]=smate[12+P]-12;phi[P]=cmate[P]-12;}
  if(!signvalid(mu,nu,phi))return;
  Rec r;r.r=pairrank(mu,nu,phi);memcpy(r.mu,mu,48);memcpy(r.nu,nu,48);memcpy(r.phi,phi,48);found.push_back(r);emitted++;}
void dfs(){
  if(emitted>=cap||nodes>5000000)return; nodes++;
  int v=-1;for(int i=0;i<24;i++)if(smate[i]==-1){v=i;break;}
  if(v>=0){ vector<int> cand;for(int w=v+1;w<24;w++)if(((w<12)==(v<12))&&smate[w]==-1)cand.push_back(w);
    shuffle(cand.begin(),cand.end(),rng);
    for(int w:cand){vector<array<int,3>> u;if(addEdge(v,w,u))dfs();undoAll(u);if(emitted>=cap)return;} return;}
  v=-1;for(int i=0;i<12;i++)if(cmate[i]==-1){v=i;break;}
  if(v<0){emit();return;}
  vector<int> cand;for(int w=12;w<24;w++)if(cmate[w]==-1)cand.push_back(w);
  shuffle(cand.begin(),cand.end(),rng);
  for(int w:cand){vector<array<int,3>> u;if(addEdge(v,w,u))dfs();undoAll(u);if(emitted>=cap)return;}
}
int main(int argc,char**argv){
  rng.seed(atol(argv[1]));int ngroups=atoi(argv[2]);cap=atol(argv[3]);int ncomp=atoi(argv[4]);int maxord=atoi(argv[5]);
  SymComp cp;map<string,array<int,4>> best; // key -> minpair, mintriple, count, nconfigs
  for(int gi=0;gi<ngroups;gi++){
    int p6[6];for(int i=0;i<6;i++)p6[i]=i;shuffle(p6,p6+6,rng);int fl[6];for(int i=0;i<6;i++)fl[i]=rng()%2;
    // bias toward small order by taking powers: random element, then power
    int s[12];for(int l=0;l<6;l++)for(int e=0;e<2;e++)s[2*l+e]=2*p6[l]+(e^fl[l]);
    int tau=rng()%2;
    // order of (s,tau)
    auto compose=[&](int*a,int ta,int*b,int tb,int*out){for(int i=0;i<12;i++)out[i]=a[b[i]];return ta^tb;};
    int cur[12],id[12];for(int i=0;i<12;i++)id[i]=cur[i]=i;int tc=0,ord=0;
    do{tc=compose(s,tau,cur,tc,cur);ord++;}while(!((tc==0)&&memcmp(cur,id,sizeof id)==0)&&ord<100);
    // power to get desired order
    int pw=1;if(ord>maxord){ // find divisor power: raise to ord/d for d|ord, d<=maxord largest
      int bestd=1;for(int d=2;d<=maxord;d++)if(ord%d==0)bestd=d;pw=ord/bestd;}
    int s2[12];int t2=0;for(int i=0;i<12;i++)s2[i]=i;for(int k=0;k<pw;k++){int tmp[12];t2=compose(s,tau,s2,t2,tmp);memcpy(s2,tmp,sizeof tmp);} 
    int ord2=1;{int c2[12];memcpy(c2,s2,sizeof c2);int tt=t2;while(!(tt==0&&memcmp(c2,id,sizeof id)==0)){int tmp[12];tt=compose(s2,t2,c2,tt,tmp);memcpy(c2,tmp,sizeof tmp);ord2++;if(ord2>100)break;}}
    if(ord2==1)continue;
    for(int P=0;P<12;P++){gv[P]=t2?12+s2[P]:s2[P];gv[12+P]=t2?s2[P]:12+s2[P];}
    int fixp=0;for(int P=0;P<12;P++)fixp+=(s2[P]==P);
    memset(smate,-1,sizeof smate);memset(cmate,-1,sizeof cmate);found.clear();emitted=0;nodes=0;dfs();
    if(found.empty())continue;
    int mp=99,mt=99;
    for(auto&r:found){ if(r.r<mp)mp=r.r; }
    // triple completions for the lowest pair-rank configs and some random ones
    sort(found.begin(),found.end(),[](const Rec&a,const Rec&b){return a.r<b.r;});
    int ntry=min((int)found.size(),20);
    Rec bestrec;int bestT=99;int besty=0;int bestS=99,nsym=0;Cfg bestCfgS;Rec bestrecS;int bestyS=0;
    for(int i=0;i<ntry;i++){Rec&r=found[i];
      for(int y=0;y<12;y++)for(int it=0;it<ncomp;it++){Cfg c;memcpy(c.mu,r.mu,48);memcpy(c.nu,r.nu,48);memcpy(c.phi,r.phi,48);c.y=y;if(!cp.run(&c,&rng,3000))continue;int G[34][34];gram(c,G);int rt=rank7n(G,34);if(rt<bestT){bestT=rt;bestrec=r;besty=y;}}}
    for(int i=0;i<ntry;i++){Rec&r=found[i];
      for(int y=0;y<12;y++){ if(s2[y]!=y)continue; for(int it=0;it<ncomp;it++){Cfg c;memcpy(c.mu,r.mu,48);memcpy(c.nu,r.nu,48);memcpy(c.phi,r.phi,48);c.y=y;if(!cp.runS(&c,&rng,150,gv,s2))continue;nsym++;int G[34][34];gram(c,G);int rt=rank7n(G,34);if(rt<bestS){bestS=rt;bestrecS=r;bestyS=y;bestCfgS=c;}}}}
    char key[100];snprintf(key,100,"ord%d tau%d fixpts%d",ord2,t2,fixp);
    printf("%s: configs %ld minpair %d mintriple %d",key,emitted,mp,bestT);
    if(bestT<99){printf("  [");for(int i=0;i<12;i++)printf("%d ",bestrec.mu[i]);for(int i=0;i<12;i++)printf("%d ",bestrec.nu[i]);for(int i=0;i<12;i++)printf("%d ",bestrec.phi[i]);printf("y%d]",besty);}
    printf("  | symmetric completions %d: min %d",nsym,bestS);
    if(bestS<99){printf(" [");for(int i=0;i<12;i++)printf("%d ",bestrecS.mu[i]);for(int i=0;i<12;i++)printf("%d ",bestrecS.nu[i]);for(int i=0;i<12;i++)printf("%d ",bestrecS.phi[i]);printf("y%d]",bestyS);}
    if(bestS<=atoi(argv[6])){printf("\nDUMP rank %d y %d: mu ",bestS,bestyS);for(int i=0;i<12;i++)printf("%d ",bestCfgS.mu[i]);printf("nu ");for(int i=0;i<12;i++)printf("%d ",bestCfgS.nu[i]);printf("phi ");for(int i=0;i<12;i++)printf("%d ",bestCfgS.phi[i]);printf("p1 ");for(int u=0;u<10;u++)printf("%d,%d ",bestCfgS.p1[u][0],bestCfgS.p1[u][1]);printf("p2 ");for(int u=0;u<10;u++)printf("%d,%d ",bestCfgS.p2[u][0],bestCfgS.p2[u][1]);printf("rho ");for(int i=0;i<12;i++)printf("%d ",bestCfgS.rho[i]);}
    printf("\n");fflush(stdout);
  }
}
