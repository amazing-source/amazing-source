// Brute force: number of 6-cycles and 7-cycles, 6-cycles by number of chords, prisms, and square layers.
#include <bits/stdc++.h>
using namespace std;
int n; vector<vector<int>> adj; vector<vector<char>> A;
int main(int argc,char**argv){ ifstream f(argv[1]); f>>n; adj.assign(n,{}); A.assign(n,vector<char>(n,0)); string line; getline(f,line);
  for(int i=0;i<n;i++){ getline(f,line); istringstream ss(line); int j; while(ss>>j){adj[i].push_back(j); A[i][j]=1;} }
  long long c6=0,c7=0; map<int,long long> c6chords;
  vector<int> p(7); vector<char> on(n,0);
  function<void(int)> rec=[&](int d){ int u=p[d-1];
    if(d==6){ if(A[u][p[0]]){ c6++; int ch=0; for(int i=0;i<6;i++) for(int j=i+2;j<6;j++){ if(i==0&&j==5) continue; ch+=A[p[i]][p[j]]; } c6chords[ch]++; } }
    if(d==7){ if(A[u][p[0]]) c7++; return; }
    for(int v:adj[u]) if(!on[v] && v>p[0]){ on[v]=1; p[d]=v; rec(d+1); on[v]=0; } };
  for(int s=0;s<n;s++){ on[s]=1; p[0]=s; rec(1); on[s]=0; }
  // each cycle counted twice (two directions) with its minimum vertex first
  long long P=0; // prisms: two disjoint triangles joined by a perfect matching (induced)
  vector<array<int,3>> tri; for(int a=0;a<n;a++) for(int b:adj[a]) if(b>a) for(int c:adj[b]) if(c>b && A[a][c]) tri.push_back({a,b,c});
  for(auto&t:tri) for(auto&s:tri){ if(!(t<s)) continue; set<int> U(t.begin(),t.end()); bool dis=true; for(int x:s) if(U.count(x)) dis=false; if(!dis) continue;
    int m=0; for(int x:t) for(int y:s) m+=A[x][y]; if(m!=3) continue; bool ok=true; for(int x:t){int c=0; for(int y:s) c+=A[x][y]; if(c!=1) ok=false;} if(ok) P++; }
  // square layers for one square
  int a=0,b=adj[0][0],c=-1,d=-1; for(int x:adj[b]) if(x!=a && !A[a][x]){c=x;break;} for(int x:adj[a]) if(x!=b && A[x][c] && !A[x][b]){d=x;break;}
  int touch1=0,touch2=0,far=0; for(int v=0;v<n;v++){ if(v==a||v==b||v==c||v==d) continue; int t=A[v][a]+A[v][b]+A[v][c]+A[v][d]; if(t==0) far++; else if(t==1) touch1++; else touch2++; }
  printf("%s: 6-cycles %lld 7-cycles %lld prisms %lld | 6-cycles by chords:", argv[1], c6/2, c7/2, P); for(auto&[k,v]:c6chords) printf(" %d:%lld",k,v/2);
  printf(" | square layers: tips %d singles %d far %d\n", touch2, touch1, far);
}
