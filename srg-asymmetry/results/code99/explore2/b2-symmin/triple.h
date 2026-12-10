// Triple (line pair + star X_y) model.  Vertices of the 34-vertex residual set:
//  0..11  (x;P)   12..23 (x';P)   24..33 outer star vertices u_Q for the 10 points Q not in {y,y^1}
// labels: pair vertex = {line0 side, point P};  u_Q = {y, Q}
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <random>
#include <algorithm>
#include <array>
#include <cstring>
using namespace std;
static int inv7[7]={0,1,4,5,2,3,6};
static inline int md(int a){a%=7;return a<0?a+7:a;}
struct Cfg { int mu[12],nu[12],phi[12],y; int p1[10][2],p2[10][2]; int rho[12]; /*rho on [a=0,b=1,u0..u9]=2..11*/ int Q[10]; };
// label of vertex: list of (line, side) points; pair-line = line 0.
static void labelOf(const Cfg&c,int v,int out[2][2]){
  if(v<12){out[0][0]=0;out[0][1]=0;out[1][0]=v/2+1;out[1][1]=v%2;}
  else if(v<24){out[0][0]=0;out[0][1]=1;int P=v-12;out[1][0]=P/2+1;out[1][1]=P%2;}
  else {int P=c.y;out[0][0]=P/2+1;out[0][1]=P%2;int Q=c.Q[v-24];out[1][0]=Q/2+1;out[1][1]=Q%2;}
}
static int pval(int l1[2][2],int l2[2][2]){int s=4;for(int i=0;i<2;i++)for(int j=0;j<2;j++)if(l1[i][0]==l2[j][0])s+=4+((l1[i][1]==l2[j][1])?2:-2);return md(s);}
// adjacency among 34 vertices
static void adjacency(const Cfg&c,int A[34][34]){
  memset(A,0,sizeof(int)*34*34);
  auto e=[&](int a,int b){A[a][b]=A[b][a]=1;};
  for(int P=0;P<12;P++){e(P,c.mu[P]);e(12+P,12+c.nu[P]);e(P,12+c.phi[P]);}
  int y=c.y;
  for(int u=0;u<10;u++){ for(int k=0;k<2;k++){e(24+u,c.p1[u][k]);e(24+u,12+c.p2[u][k]);} }
  // rho: positions 0=a=(x;y)=vertex y, 1=b=(x';y)=vertex 12+y, 2+u = outer u
  auto vid=[&](int t){return t==0?y:(t==1?12+y:24+t-2);};
  for(int t=0;t<12;t++){int s=c.rho[t]; if(t<s) e(vid(t),vid(s));}
}
static void gram(const Cfg&c,int G[34][34]){
  int A[34][34];adjacency(c,A);
  static int L[34][2][2]; for(int v=0;v<34;v++)labelOf(c,v,L[v]);
  for(int i=0;i<34;i++)for(int j=0;j<34;j++) G[i][j]= i==j?5:md(1-2*A[i][j]-pval(L[i],L[j]));
}
static int rank7n(int G[34][34],int n){
  int M[34][34];memcpy(M,G,sizeof M);int r=0;
  for(int c=0;c<n&&r<n;c++){int pv=-1;for(int i=r;i<n;i++)if(M[i][c]){pv=i;break;}if(pv<0)continue;
    if(pv!=r)for(int j=0;j<n;j++)swap(M[r][j],M[pv][j]);
    int iv=inv7[M[r][c]];for(int j=0;j<n;j++)M[r][j]=M[r][j]*iv%7;
    for(int i=0;i<n;i++)if(i!=r&&M[i][c]){int f=M[i][c];for(int j=0;j<n;j++)M[i][j]=md(M[i][j]-f*M[r][j]);}
    r++;}
  return r;}
// H-graph on 49 vertices: 0=v, 1..14 points (P index 0..11 -> 1+P; x=13,x'=14), then 34 star vertices at 15..
// returns true if common-neighbour counts are lambda/mu-compatible
static bool hcheck(const Cfg&c,int*bad=nullptr){
  int A[34][34];adjacency(c,A);
  const int n=49; static int H[49][49]; memset(H,0,sizeof H);
  auto e=[&](int a,int b){H[a][b]=H[b][a]=1;};
  for(int p=1;p<=14;p++)e(0,p);
  for(int P=0;P<12;P+=2)e(1+P,2+P);  e(13,14);
  for(int i=0;i<34;i++)for(int j=i+1;j<34;j++)if(A[i][j])e(15+i,15+j);
  for(int v=0;v<34;v++){ int lab[2][2];labelOf(c,v,lab);
    for(int k=0;k<2;k++){int pt= lab[k][0]==0? 13+lab[k][1] : 1+2*(lab[k][0]-1)+lab[k][1]; e(15+v,pt);} }
  for(int i=0;i<n;i++){int d=0;for(int j=0;j<n;j++)d+=H[i][j]; if(d>14)return false;}
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int cn=0;for(int k=0;k<n;k++)cn+=H[i][k]&H[j][k]; if(H[i][j]){if(cn>1)return false;}else if(cn>2)return false;}
  return true;
}
// random sign-valid pair config
static bool signvalid(const int*mu,const int*nu,const int*phi){
  int phinv[12];for(int i=0;i<12;i++)phinv[phi[i]]=i;
  for(int y=0;y<12;y++)for(int S=0;S<12;S++){int nx,ny;if(S==y){nx=ny=1-(phi[S]==S);}else{nx=2-(S==(y^1))-(mu[S]==y)-(phi[S]==y);ny=2-(S==(y^1))-(nu[S]==y)-(phinv[S]==y);}if(nx<0||ny<0)return false;}
  for(int S=0;S<12;S++)for(int T=0;T<12;T++){int kt=(phi[S]==T)?1-(S==T):2-(S==T)-(phi[mu[S]]==T)-(phi[S]==nu[T]);if(kt<0)return false;}
  return true;}
static void randpair(mt19937_64&rng,int*mu,int*nu,int*phi){
  int idx[12];for(int i=0;i<12;i++)idx[i]=i;
  shuffle(idx,idx+12,rng);for(int e=0;e<6;e++){mu[idx[2*e]]=idx[2*e+1];mu[idx[2*e+1]]=idx[2*e];}
  shuffle(idx,idx+12,rng);for(int e=0;e<6;e++){nu[idx[2*e]]=idx[2*e+1];nu[idx[2*e+1]]=idx[2*e];}
  shuffle(idx,idx+12,rng);for(int i=0;i<12;i++)phi[i]=idx[i];}
// Complete the third star by randomized DFS.  Returns true on success.
struct Comp{
  Cfg*c;mt19937_64*rng;int capx[12],capy[12];long nodes,limit;int NX[12][12],NY[12][12];
  unsigned long long Nb[49];
  static int ptIdx(int line,int side){return line==0?13+side:1+2*(line-1)+side;}
  void setE(int a,int b){Nb[a]|=1ULL<<b;Nb[b]|=1ULL<<a;}
  void unsetE(int a,int b){Nb[a]&=~(1ULL<<b);Nb[b]&=~(1ULL<<a);}
  bool chk(int i,int j){ if(i==j)return true; int cn=__builtin_popcountll(Nb[i]&Nb[j]); return cn<=((Nb[i]>>j)&1?1:2);}
  bool chkAround(int w){ for(int j=0;j<49;j++)if(!chk(w,j))return false;
    // pairs inside N(w)
    unsigned long long m=Nb[w];for(int p=0;p<49;p++)if((m>>p)&1)for(int q=p+1;q<49;q++)if((m>>q)&1)if(!chk(p,q))return false; return true;}
  void baseH(){ memset(Nb,0,sizeof Nb); for(int p=1;p<=14;p++)setE(0,p); for(int P=0;P<12;P+=2)setE(1+P,2+P); setE(13,14);
    int A[34][34];Cfg tmp=*c;adjacency(tmp,A);
    for(int P=0;P<12;P++){setE(15+P,15+c->mu[P]);setE(27+P,27+c->nu[P]);setE(15+P,27+c->phi[P]);}
    for(int P=0;P<12;P++){setE(15+P,13);setE(15+P,1+P);setE(27+P,14);setE(27+P,1+P);}
  }
  vector<array<int,2>> opts; // unordered pairs (S<T) not mu-matched
  vector<array<int,2>> optsn;
  bool dfs(int u){
    if(++nodes>limit)return false;
    if(u==0){baseH();}
    if(u==10){for(int S=0;S<12;S++)if(capx[S]||capy[S])return false;return matchrho();}
    // remaining capacity prune
    vector<int> o1(opts.size()),o2(optsn.size());for(size_t i=0;i<o1.size();i++)o1[i]=i;for(size_t i=0;i<o2.size();i++)o2[i]=i;
    shuffle(o1.begin(),o1.end(),*rng);shuffle(o2.begin(),o2.end(),*rng);
    int Qu=c->Q[u];
    for(int i1:o1){auto&a=opts[i1];if(!capx[a[0]]||!capx[a[1]])continue; if(NX[Qu][a[0]]<1||NX[Qu][a[1]]<1)continue;
      capx[a[0]]--;capx[a[1]]--;
      for(int i2:o2){auto&b=optsn[i2];if(!capy[b[0]]||!capy[b[1]])continue; if(NY[Qu][b[0]]<1||NY[Qu][b[1]]<1)continue;
        capy[b[0]]--;capy[b[1]]--;c->p1[u][0]=a[0];c->p1[u][1]=a[1];c->p2[u][0]=b[0];c->p2[u][1]=b[1];
        // pairwise legality with previous u' (non-adjacent unknown yet): common count of pi/pi' sets must be <=1 combined if nonadjacent, 0 if adjacent -> at most 2 sums; prune >2
        int uv=39+u; int ptY=ptIdx(c->y/2+1,c->y%2), ptQ=ptIdx(c->Q[u]/2+1,c->Q[u]%2);
        setE(uv,ptY);setE(uv,ptQ);setE(uv,15+a[0]);setE(uv,15+a[1]);setE(uv,27+b[0]);setE(uv,27+b[1]);
        bool ok=chkAround(uv);
        if(ok&&dfs(u+1))return true;
        unsetE(uv,ptY);unsetE(uv,ptQ);unsetE(uv,15+a[0]);unsetE(uv,15+a[1]);unsetE(uv,27+b[0]);unsetE(uv,27+b[1]);
        capy[b[0]]++;capy[b[1]]++;}
      capx[a[0]]++;capx[a[1]]++;}
    return false;}
  bool matchrho(){
    int y=c->y;
    // positions: 0=a,1=b, 2+u outer
    int pa=-1,pb=-1;
    for(int u=0;u<10;u++){for(int k=0;k<2;k++){if(c->p1[u][k]==y)pa=u;if(c->p2[u][k]==y)pb=u;}}
    int rho[12];for(int i=0;i<12;i++)rho[i]=-1;
    if(c->phi[y]==y){rho[0]=1;rho[1]=0;if(pa>=0||pb>=0)return false;}
    else{ if(pa<0||pb<0||pa==pb)return false; rho[0]=2+pa;rho[2+pa]=0;rho[1]=2+pb;rho[2+pb]=1;
      // u adjacent to a: pi'(u) must avoid phi(y); u adjacent to b: pi(u) must avoid phi^{-1}(y)
      for(int k=0;k<2;k++){ if(c->p2[pa][k]==c->phi[y])return false; }
      int pinv=-1;for(int i=0;i<12;i++)if(c->phi[i]==y)pinv=i;
      for(int k=0;k<2;k++){ if(c->p1[pb][k]==pinv)return false; }
    }
    vector<int> rem;for(int u=0;u<10;u++)if(rho[2+u]<0)rem.push_back(u);
    return matchrem(rem,rho);}
  static int common(const Cfg*c,int u,int w,int&c1,int&c2){c1=c2=0;for(int s=0;s<2;s++)for(int t=0;t<2;t++){c1+=(c->p1[u][s]==c->p1[w][t]);c2+=(c->p2[u][s]==c->p2[w][t]);}return c1+c2;}
  bool matchrem(vector<int>&rem,int*rho){
    // random perfect matching of rem with edge-constraints; also nonmatched pairs have <=1 common
    if(rem.empty()){
      // check nonmatched pairs ok already (<=1 enforced in dfs). Matched pairs need 0 common: enforced in choice below
      memcpy(c->rho,rho,sizeof(int)*12);return hcheck(*c);}
    int a=rem[0];vector<int> cand(rem.begin()+1,rem.end());shuffle(cand.begin(),cand.end(),*rng);
    for(int b:cand){int c1,c2;if(common(c,a,b,c1,c2)!=0)continue;
      vector<int> r2;for(int z:rem)if(z!=a&&z!=b)r2.push_back(z);
      rho[2+a]=2+b;rho[2+b]=2+a;if(matchrem(r2,rho))return true;rho[2+a]=rho[2+b]=-1;}
    return false;}
  bool run(Cfg*cc,mt19937_64*r,long lim){
    c=cc;rng=r;nodes=0;limit=lim;int y=c->y;
    int phinv[12];for(int i=0;i<12;i++)phinv[c->phi[i]]=i;
    for(int yy=0;yy<12;yy++)for(int S=0;S<12;S++){ if(S==yy){NX[yy][S]=NY[yy][S]=1-(c->phi[S]==S);} else {NX[yy][S]=2-(S==(yy^1))-(c->mu[S]==yy)-(c->phi[S]==yy);NY[yy][S]=2-(S==(yy^1))-(c->nu[S]==yy)-(phinv[S]==yy);} }
    for(int S=0;S<12;S++){ if(S==y){capx[S]=capy[S]=1-(c->phi[S]==S);} else {capx[S]=2-(S==(y^1))-(c->mu[S]==y)-(c->phi[S]==y);capy[S]=2-(S==(y^1))-(c->nu[S]==y)-(phinv[S]==y);} }
    opts.clear();optsn.clear();
    for(int S=0;S<12;S++)for(int T=S+1;T<12;T++){if(c->mu[S]!=T)opts.push_back({S,T});if(c->nu[S]!=T)optsn.push_back({S,T});}
    int k=0;for(int Q=0;Q<12;Q++)if(Q!=y&&Q!=(y^1))c->Q[k++]=Q;
    return dfs(0);}
};
// ---- symmetric completion: g=(gv on 24 pair vertices, sg on 12 points) must fix y and the final configuration ----
struct SymComp : Comp {
  int gv24[24],sg[12],qidx[12],gu[10]; // gu: image of outer index
  bool assigned[10];
  bool dfsS(int u){
    if(++nodes>limit)return false;
    if(u==0)baseH();
    while(u<10&&assigned[u])u++;
    if(u==10){for(int S=0;S<12;S++)if(capx[S]||capy[S])return false;return matchrhoS();}
    int Qu=c->Q[u];
    vector<int> o1(opts.size()),o2(optsn.size());for(size_t i=0;i<o1.size();i++)o1[i]=i;for(size_t i=0;i<o2.size();i++)o2[i]=i;
    shuffle(o1.begin(),o1.end(),*rng);shuffle(o2.begin(),o2.end(),*rng);
    for(int i1:o1)for(int i2:o2){
      auto&a=opts[i1];auto&b=optsn[i2];
      // orbit of u
      int orb[12],n=0,x=u;do{orb[n++]=x;x=gu[x];}while(x!=u&&n<12);
      int na[12][4];int vs[4]={a[0],a[1],12+b[0],12+b[1]};
      bool ok=true;
      int cur[4]={vs[0],vs[1],vs[2],vs[3]};
      // apply g repeatedly
      for(int k=0;k<n&&ok;k++){ for(int t=0;t<4;t++)na[k][t]=cur[t]; for(int t=0;t<4;t++)cur[t]=gv24[cur[t]]; }
      // after n steps must return to the original set
      {int s1[4]={cur[0],cur[1],cur[2],cur[3]};sort(s1,s1+4);int s0[4]={vs[0],vs[1],vs[2],vs[3]};sort(s0,s0+4);for(int t=0;t<4;t++)if(s0[t]!=s1[t])ok=false;}
      if(!ok)continue;
      // apply: record
      struct Saved{int u;int p1[2],p2[2];};
      vector<int> done;bool fail=false;
      for(int k=0;k<n&&!fail;k++){int uk=orb[k];int pa[2],pb[2],ia=0,ib=0;
        for(int t=0;t<4;t++){int v=na[k][t];if(v<12)pa[ia++]=v;else pb[ib++]=v-12;}
        if(ia!=2||ib!=2){fail=true;break;}
        if(pa[0]>pa[1])swap(pa[0],pa[1]);if(pb[0]>pb[1])swap(pb[0],pb[1]);
        int Qk=c->Q[uk];
        if(NX[Qk][pa[0]]<1||NX[Qk][pa[1]]<1||NY[Qk][pb[0]]<1||NY[Qk][pb[1]]<1){fail=true;break;}
        if(capx[pa[0]]<1||capx[pa[1]]<1||capy[pb[0]]<1||capy[pb[1]]<1){fail=true;break;}
        // mu-nonmatched check
        if(c->mu[pa[0]]==pa[1]||c->nu[pb[0]]==pb[1]){fail=true;break;}
        capx[pa[0]]--;capx[pa[1]]--;capy[pb[0]]--;capy[pb[1]]--;
        c->p1[uk][0]=pa[0];c->p1[uk][1]=pa[1];c->p2[uk][0]=pb[0];c->p2[uk][1]=pb[1];assigned[uk]=true;done.push_back(uk);
        int uv=39+uk,ptY=ptIdx(c->y/2+1,c->y%2),ptQ=ptIdx(Qk/2+1,Qk%2);
        setE(uv,ptY);setE(uv,ptQ);setE(uv,15+pa[0]);setE(uv,15+pa[1]);setE(uv,27+pb[0]);setE(uv,27+pb[1]);
        if(!chkAround(uv)){fail=true;break;}
      }
      if(!fail&&dfsS(u+1))return true;
      for(int uk:done){int uv=39+uk,ptY=ptIdx(c->y/2+1,c->y%2),ptQ=ptIdx(c->Q[uk]/2+1,c->Q[uk]%2);
        capx[c->p1[uk][0]]++;capx[c->p1[uk][1]]++;capy[c->p2[uk][0]]++;capy[c->p2[uk][1]]++;
        unsetE(uv,ptY);unsetE(uv,ptQ);unsetE(uv,15+c->p1[uk][0]);unsetE(uv,15+c->p1[uk][1]);unsetE(uv,27+c->p2[uk][0]);unsetE(uv,27+c->p2[uk][1]);assigned[uk]=false;}
    }
    return false;}
  int vmap(int t){ // rho position -> g image position
    if(t==0||t==1){int v=(t==0)?c->y:12+c->y;int w=gv24[v];return w==c->y?0:1;}
    return 2+gu[t-2];}
  bool matchrhoS(){
    int y=c->y;int pa=-1,pb=-1;
    for(int u=0;u<10;u++)for(int k=0;k<2;k++){if(c->p1[u][k]==y)pa=u;if(c->p2[u][k]==y)pb=u;}
    int rho[12];for(int i=0;i<12;i++)rho[i]=-1;
    if(c->phi[y]==y){rho[0]=1;rho[1]=0;if(pa>=0||pb>=0)return false;}
    else{if(pa<0||pb<0||pa==pb)return false;rho[0]=2+pa;rho[2+pa]=0;rho[1]=2+pb;rho[2+pb]=1;}
    // check rho so far equivariant for pre-set edges
    for(int t=0;t<12;t++)if(rho[t]>=0){int a=vmap(t),b=vmap(rho[t]);if(rho[a]>=0&&rho[a]!=b)return false;}
    return matchS(rho);}
  bool matchS(int*rho){
    int a=-1;for(int t=0;t<12;t++)if(rho[t]<0){a=t;break;}
    if(a<0){memcpy(c->rho,rho,sizeof(int)*12);return hcheck(*c);}
    for(int b=a+1;b<12;b++){if(rho[b]>=0)continue;
      int sv[12];memcpy(sv,rho,sizeof sv);
      int x=a,yv=b;bool ok=true;int guard=0;
      do{ if(rho[x]==yv&&rho[yv]==x){} else if(rho[x]>=0||rho[yv]>=0||x==yv){ok=false;break;} else {rho[x]=yv;rho[yv]=x;}
        x=vmap(x);yv=vmap(yv);guard++;}while(!((x==a&&yv==b)||(x==b&&yv==a))&&guard<20);
      if(ok&&matchS(rho))return true;
      memcpy(rho,sv,sizeof sv);}
    return false;}
  bool runS(Cfg*cc,mt19937_64*r,long lim,const int*g24,const int*sig){
    memcpy(gv24,g24,sizeof gv24);memcpy(sg,sig,sizeof sg);
    if(sg[cc->y]!=cc->y)return false;
    c=cc;rng=r;nodes=0;limit=lim;int y=c->y;
    int k=0;for(int Q=0;Q<12;Q++)if(Q!=y&&Q!=(y^1)){c->Q[k]=Q;qidx[Q]=k;k++;}
    for(int u=0;u<10;u++){gu[u]=qidx[sg[c->Q[u]]];assigned[u]=false;}
    int phinv[12];for(int i=0;i<12;i++)phinv[c->phi[i]]=i;
    for(int yy=0;yy<12;yy++)for(int S=0;S<12;S++){ if(S==yy){NX[yy][S]=NY[yy][S]=1-(c->phi[S]==S);} else {NX[yy][S]=2-(S==(yy^1))-(c->mu[S]==yy)-(c->phi[S]==yy);NY[yy][S]=2-(S==(yy^1))-(c->nu[S]==yy)-(phinv[S]==yy);} }
    for(int S=0;S<12;S++){ if(S==y){capx[S]=capy[S]=1-(c->phi[S]==S);} else {capx[S]=2-(S==(y^1))-(c->mu[S]==y)-(c->phi[S]==y);capy[S]=2-(S==(y^1))-(c->nu[S]==y)-(phinv[S]==y);} }
    opts.clear();optsn.clear();
    for(int S=0;S<12;S++)for(int T=S+1;T<12;T++){if(c->mu[S]!=T)opts.push_back({S,T});if(c->nu[S]!=T)optsn.push_back({S,T});}
    return dfsS(0);}
};
