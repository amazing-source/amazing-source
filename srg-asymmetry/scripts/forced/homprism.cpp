#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){ ifstream f(argv[1]); int n; f>>n; vector<vector<int>> adj(n); vector<vector<char>> A(n,vector<char>(n,0)); string line; getline(f,line);
  for(int i=0;i<n;i++){ getline(f,line); istringstream ss(line); int j; while(ss>>j){adj[i].push_back(j); A[i][j]=1;} }
  long long h=0; // hom(prism): ordered (a,b,c) closed 3-walk, (a',b',c') closed 3-walk, a~a', b~b', c~c'
  for(int a=0;a<n;a++) for(int b:adj[a]) for(int c:adj[b]) if(A[c][a]) for(int x:adj[a]) for(int y:adj[b]) if(A[x][y]) for(int z:adj[c]) if(A[y][z]&&A[z][x]) h++;
  printf("%s hom(prism) = %lld\n", argv[1], h); }
