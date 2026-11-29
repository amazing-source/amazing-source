/* Count vertex subsets S that induce an even number of edges (n <= 30), by Gray code.
   The count equals 2^(n-1) + (bias)/2 where the bias carries the Arf invariant of the
   quadratic form Q(x) = sum_{i<j} A_ij x_i x_j over GF(2). */
#include <stdio.h>
#include <stdint.h>
int main(void){
    int n; if(scanf("%d",&n)!=1||n>30) return 1;
    uint32_t adj[32];
    for(int i=0;i<n;i++){ char b[64]; if(scanf("%63s",b)!=1) return 1; adj[i]=0; for(int j=0;j<n;j++) if(b[j]=='1') adj[i]|=1u<<j; }
    uint32_t S=0; int par=0; long long even=1, total=1LL<<n;
    for(uint32_t g=1; g<(1u<<n); g++){
        int i=__builtin_ctz(g);
        par ^= __builtin_popcount(adj[i]&S)&1;
        S ^= 1u<<i;
        if(!par) even++;
    }
    printf("%lld %lld\n", even, even - (total>>1));
    return 0;
}
