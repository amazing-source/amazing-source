/* latin2g6.c -- Latin squares (one per line, n*n digits, row by row) -> graph6 of the Latin square graph:
 * vertices = cells, adjacent when in the same row, the same column or with the same symbol.  n <= 8. */
#include <stdio.h>
#include <string.h>
int main(void) {
    static char line[1024];
    while (fgets(line,sizeof line,stdin)) {
        int len=strlen(line); while (len && (line[len-1]=='\n'||line[len-1]=='\r')) line[--len]=0;
        int n=0; while (n*n<len) n++; if (n*n!=len || n<2) continue;
        int N=n*n; static unsigned char A[64][64];
        for (int i=0;i<N;i++) for (int j=0;j<N;j++)
            A[i][j] = i!=j && (i/n==j/n || i%n==j%n || line[i]==line[j]);
        if (N<=62) putchar(N+63); else { putchar(126); putchar(63+(N>>12)); putchar(63+((N>>6)&63)); putchar(63+(N&63)); }
        int bit=0,cur=0;
        for (int j=1;j<N;j++) for (int i=0;i<j;i++) { cur=(cur<<1)|A[i][j]; if (++bit==6) { putchar(cur+63); bit=0; cur=0; } }
        if (bit) putchar((cur<<(6-bit))+63);
        putchar('\n');
    }
    return 0;
}
