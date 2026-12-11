#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){ ifstream f(argv[1]); int n; f>>n; vector<vector<int>> adj(n); vector<vector<char>> A(n, vector<char>(n,0));
  string line; getline(f,line); for(int i=0;i<n;i++){ getline(f,line); istringstream ss(line); int j; while(ss>>j){adj[i].push_back(j); A[i][j]=1;} }
  long long byChords[6]={0};
  for(int a=0;a<n;a++) for(int b:adj[a]) for(int c:adj[b]) if(c!=a) for(int d:adj[c]) if(d!=a&&d!=b) for(int e:adj[d]) if(e!=a&&e!=b&&e!=c&&A[e][a]){
    int ch=A[a][c]+A[a][d]+A[b][d]+A[b][e]+A[c][e]; byChords[ch]++; }
  long long tot=0; for(int i=0;i<6;i++){ tot+=byChords[i]; }
  printf("%s: 5-cycles %lld  induced(0 chords) %lld  houses(1 chord) %lld  2+ chords %lld\n", argv[1], tot/10, byChords[0]/10, byChords[1]/10, (byChords[2]+byChords[3]+byChords[4]+byChords[5])/10);
}
