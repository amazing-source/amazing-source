#include <bits/stdc++.h>
using namespace std;
int n; vector<vector<int>> adj; vector<vector<char>> A; long long c8=0; int p[8]; vector<char> on;
void rec(int d){ int u=p[d-1]; if(d==8){ if(A[u][p[0]]) c8++; return; } for(int v:adj[u]) if(!on[v] && v>p[0]){ on[v]=1; p[d]=v; rec(d+1); on[v]=0; } }
int main(int argc,char**argv){ ifstream f(argv[1]); f>>n; adj.assign(n,{}); A.assign(n,vector<char>(n,0)); on.assign(n,0); string line; getline(f,line);
  for(int i=0;i<n;i++){ getline(f,line); istringstream ss(line); int j; while(ss>>j){adj[i].push_back(j); A[i][j]=1;} }
  for(int s=0;s<n;s++){ on[s]=1; p[0]=s; rec(1); on[s]=0; } printf("%s 8-cycles %lld\n", argv[1], c8/2); }
