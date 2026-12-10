// symmetric configuration generator: ./gen seed attempts ngens(1|2) maxorder  -> lines "r<rank> stab<S> tag | mu nu phi" on stdout
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <random>
#include <set>
#include <string>
using namespace std;
static int inv7[7]={0,1,4,5,2,3,6};
static inline int md(int a){a%=7;return a<0?a+7:a;}
typedef array<int,2> Pt;
static int pval(const vector<Pt>&l1,const vector<Pt>&l2){int s=4;for(auto&a:l1)for(auto&b:l2)if(a[0]==b[0])s+=4+2*((a[1]==0?1:-1)*(b[1]==0?1:-1));return md(s);}
static Pt pt(int P){return {P/2+1,P%2};}
int rankmod(vector<vector<int>> M,int n){int r=0;for(int c=0;c<n&&r<n;c++){int pv=-1;for(int i=r;i<n;i++)if(M[i][c]){pv=i;break;}if(pv<0)continue;swap(M[r],M[pv]);int iv=inv7[M[r][c]];for(int j=0;j<n;j++)M[r][j]=M[r][j]*iv%7;for(int i=r+1;i<n;i++)if(M[i][c]){int f=M[i][c];for(int j=0;j<n;j++)M[i][j]=md(M[i][j]-f*M[r][j]);}r++;}return r;}
// returns rank, or -1 if sign failure
int cfgrank(const int*mu,const int*nu,const int*phi){
  int phinv[12];for(int i=0;i<12;i++)phinv[phi[i]]=i;
  for(int y=0;y<12;y++)for(int S=0;S<12;S++){int a,b;
    if(S==y){a=b=1-(phi[S]==S);}else{a=2-(S==(y^1))-(mu[S]==y)-(phi[S]==y);b=2-(S==(y^1))-(nu[S]==y)-(phinv[S]==y);}
    if(a<0||b<0)return -1;}
  for(int S=0;S<12;S++)for(int T=0;T<12;T++){int k=(phi[S]==T)?1-(S==T):2-(S==T)-(phi[mu[S]]==T)-(phi[S]==nu[T]);if(k<0)return -1;}
  vector<vector<Pt>> LW(24);for(int w=0;w<24;w++)LW[w]={Pt{0,w<12?0:1},pt(w%12)};
  int A[24][24]={{0}};
  for(int P=0;P<12;P++){A[P][mu[P]]=1;A[12+P][12+nu[P]]=1;A[P][12+phi[P]]=A[12+phi[P]][P]=1;}
  vector<vector<int>> G(24,vector<int>(24));
  for(int i=0;i<24;i++)for(int j=0;j<24;j++)G[i][j]=(i==j)?5:md(1-2*A[i][j]-pval(LW[i],LW[j]));
  return rankmod(G,24);
}
struct Gen{int pi[12];int s;};
struct St{int mu[12],nu[12],phi[12],phinv[12];};
vector<Gen> gens;
static bool setm(int*m,int P,int Q){ if(P==Q)return false; if(m[P]==-1&&m[Q]==-1){m[P]=Q;m[Q]=P;return true;} return m[P]==Q&&m[Q]==P;}
static bool setphi(St&s,int P,int Q){ if(s.phi[P]==-1&&s.phinv[Q]==-1){s.phi[P]=Q;s.phinv[Q]=P;return true;} return s.phi[P]==Q;}
// add relation and propagate closure
bool addrel(St&s,int type,int P,int Q){
  vector<array<int,3>> q;q.push_back({type,P,Q});
  while(!q.empty()){auto [t,a,b]=q.back();q.pop_back();
    bool had;
    if(t==0){had=(s.mu[a]==b);if(!setm(s.mu,a,b))return false;}
    else if(t==1){had=(s.nu[a]==b);if(!setm(s.nu,a,b))return false;}
    else {had=(s.phi[a]==b);if(!setphi(s,a,b))return false;}
    if(had)continue;
    for(auto&g:gens){
      if(g.s==0)q.push_back({t,g.pi[a],g.pi[b]});
      else { if(t==0)q.push_back({1,g.pi[a],g.pi[b]}); else if(t==1)q.push_back({0,g.pi[a],g.pi[b]}); else q.push_back({2,g.pi[b],g.pi[a]}); }
    }
  }
  return true;
}
mt19937_64 rng;
long nodes;St RES;
bool dfs(St s){
  if(++nodes>20000)return false;
  vector<array<int,2>> un;
  for(int i=0;i<12;i++){ if(s.mu[i]==-1)un.push_back({0,i}); if(s.nu[i]==-1)un.push_back({1,i}); if(s.phi[i]==-1)un.push_back({2,i}); }
  if(un.empty()){RES=s;return true;}
  auto it=un[rng()%un.size()];int t=it[0],P=it[1];
  vector<int> vals(12);for(int i=0;i<12;i++)vals[i]=i;shuffle(vals.begin(),vals.end(),rng);
  for(int Q:vals){St s2=s;if(addrel(s2,t,P,Q)&&dfs(s2)){return true;} if(nodes>20000)return false;}
  return false;
}
void randgen(Gen&g){int perm[6]={0,1,2,3,4,5};shuffle(perm,perm+6,rng);int fl[6];for(int i=0;i<6;i++)fl[i]=rng()&1;
  for(int l=0;l<6;l++)for(int b=0;b<2;b++)g.pi[2*l+b]=2*perm[l]+(b^fl[l]);g.s=rng()&1;}
int order(const Gen&g){int cur[12],c0[12];for(int i=0;i<12;i++)cur[i]=i;int cs=0;
  for(int k=1;k<=60;k++){int nx[12];for(int i=0;i<12;i++)nx[i]=g.pi[cur[i]];for(int i=0;i<12;i++)cur[i]=nx[i];cs^=g.s;bool id=cs==0;for(int i=0;i<12;i++)if(cur[i]!=i)id=false;if(id)return k;}return 0;}
// stabiliser size in S6wrZ2 x <swap>
int stabsize(const int*mu,const int*nu,const int*phi){
  int phinv[12];for(int i=0;i<12;i++)phinv[phi[i]]=i;
  int perm[6]={0,1,2,3,4,5};int cnt=0;
  do{for(int fm=0;fm<64;fm++){int pi[12];for(int l=0;l<6;l++)for(int b=0;b<2;b++)pi[2*l+b]=2*perm[l]+(b^((fm>>l)&1));
    // s=0
    bool ok0=true,ok1=true;
    for(int P=0;P<12&&(ok0||ok1);P++){
      // s=0: mu(piP)=pi mu P, nu likewise, phi(piP)=pi phi P
      if(ok0&&!(mu[pi[P]]==pi[mu[P]]&&nu[pi[P]]==pi[nu[P]]&&phi[pi[P]]==pi[phi[P]]))ok0=false;
      // s=1: new mu = pi nu pi^-1 = mu ; i.e. mu[pi P]=pi nu P ; nu[pi P]=pi mu P ; phi[pi Q]=pi P where phi[P]=Q
      if(ok1&&!(mu[pi[P]]==pi[nu[P]]&&nu[pi[P]]==pi[mu[P]]&&phi[pi[phi[P]]]==pi[P]))ok1=false;
    }
    cnt+=ok0+ok1;}
  }while(next_permutation(perm,perm+6));
  return cnt;
}
int main(int argc,char**argv){
  long seed=atol(argv[1]),att=atol(argv[2]);int ng=atoi(argv[3]);int maxord=atoi(argv[4]);int pre=argc>5?atoi(argv[5]):0;
  rng.seed(seed);set<string> seen;
  for(long a=0;a<att;a++){
    gens.clear();string tag;
    for(int k=0;k<ng;k++){Gen g;int o;do{randgen(g);o=order(g);}while(o<2||o>maxord);gens.push_back(g);tag+="o"+to_string(o)+(g.s?"s":"")+"_";}
    St s;for(int i=0;i<12;i++)s.mu[i]=s.nu[i]=s.phi[i]=s.phinv[i]=-1;
    { bool ok=true; if(pre&1)for(int P=0;P<12&&ok;P++)ok=addrel(s,0,P,P^1); if(pre&2)for(int P=0;P<12&&ok;P++)ok=addrel(s,1,P,P^1); if(pre&4)for(int P=0;P<12&&ok;P++)ok=addrel(s,2,P,P); if(pre&8)for(int P=0;P<12&&ok;P++)ok=addrel(s,2,P,P^1); if(pre&48){int ln[6]={0,1,2,3,4,5};shuffle(ln,ln+6,rng);int mm[12];for(int k=0;k<3&&ok;k++){int a=ln[2*k],b=ln[2*k+1];int cr=rng()&1;int p0=2*a,p1=2*a+1,q0=2*b+cr,q1=2*b+(1-cr);mm[p0]=q0;mm[q0]=p0;mm[p1]=q1;mm[q1]=p1;}
      for(int P=0;P<12&&ok;P++){ if(pre&16)ok=addrel(s,0,P,mm[P]); if(pre&32)ok=ok&&addrel(s,1,P,mm[P]);} }
    if(!ok)continue; tag+="pre"+to_string(pre)+"_"; }
    nodes=0; if(!dfs(s))continue;
    int r=cfgrank(RES.mu,RES.nu,RES.phi); if(r<0)continue;
    string key;for(int i=0;i<12;i++)key+=to_string(RES.mu[i])+","; for(int i=0;i<12;i++)key+=to_string(RES.nu[i])+","; for(int i=0;i<12;i++)key+=to_string(RES.phi[i])+",";
    if(seen.count(key))continue;seen.insert(key);
    int st=(r>=20)?stabsize(RES.mu,RES.nu,RES.phi):0;
    printf("%s r%d stab%d",tag.c_str(),r,st);
    for(int i=0;i<12;i++)printf(" %d",RES.mu[i]);for(int i=0;i<12;i++)printf(" %d",RES.nu[i]);for(int i=0;i<12;i++)printf(" %d",RES.phi[i]);printf("\n");fflush(stdout);
  }
}
