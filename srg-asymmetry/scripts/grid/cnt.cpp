#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int Ea[40],Eb[40],eid[10][10],NE=0; vector<u64> facs; int dg[10]; u64 cur=0;
void rec(){int v=-1;for(int u=0;u<10;u++)if(dg[u]<2){v=u;break;} if(v<0){facs.push_back(cur);return;}
 for(int w=0;w<10;w++){if(w==v||w==(v^1)||dg[w]>=2)continue;int e=eid[v][w];if(cur>>e&1)continue;cur|=1ULL<<e;dg[v]++;dg[w]++;rec();cur&=~(1ULL<<e);dg[v]--;dg[w]--;}}
int main(){for(int a=0;a<10;a++)for(int b=a+1;b<10;b++)if(b!=(a^1)){Ea[NE]=a;Eb[NE]=b;eid[a][b]=eid[b][a]=NE++;}
 rec(); sort(facs.begin(),facs.end()); facs.erase(unique(facs.begin(),facs.end()),facs.end());
 printf("2-factors of CP(5): %zu\n",facs.size()); fflush(stdout);
 vector<vector<int>> by(40); for(size_t i=0;i<facs.size();i++) for(int e=0;e<40;e++) if(facs[i]>>e&1) by[e].push_back(i);
 // count unordered factorizations: first factor = the one containing edge 0, etc.
 long long cnt=0; u64 full=(1ULL<<40)-1;
 for(int i: by[0]){ u64 r1=full^facs[i]; int e1=__builtin_ctzll(r1);
   for(int j: by[e1]) if((facs[j]&r1)==facs[j]){ u64 r2=r1^facs[j]; int e2=__builtin_ctzll(r2);
     for(int k: by[e2]) if((facs[k]&r2)==facs[k]){ u64 r3=r2^facs[k];
       // r3 must itself be a 2-factor (10 edges, degree 2, it's automatically 2-regular since all degrees are 8-6=2)
       cnt++; } } }
 printf("unordered 2-factorizations of CP(5): %lld  (orbits under B5 >= %.0f)\n",cnt,cnt/3840.0);
}
