// Test all first factors in a projected GF(2) equation. Fits 128 quotient coordinates.
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <vector>
using word=unsigned __int128;
static int pivot(word a){
    uint64_t h=a>>64;
    return h?127-__builtin_clzll(h):63-__builtin_clzll((uint64_t)a);
}
static word readcol(){
    unsigned long long lo,hi;
    if(scanf("%llu %llu",&lo,&hi)!=2) return 0;
    return (word(hi)<<64)|lo;
}
int main(){
    int n;
    if(scanf("%d",&n)!=1||n>26||n<2) return 2;
    word M[26][26]={},row[26]={},B[128]={};
    word y=readcol();
    assert(y);
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) M[j][i]=M[i][j]=readcol();
    // Every candidate plane has some nonzero index. Fixing an arbitrary
    // index would be unsound, so scan all nonzero first factors.
    unsigned passed=0;
    for(int a=1;a<(1<<n);a++){
        int j=__builtin_ctz(a),k=0;
        int used[26];unsigned tags[128],ker[26];int d=0;
        for(int i=0;i<n;i++){
            word x=row[i]^=M[j][i];unsigned t=1u<<i;
            while(x){
                int q=pivot(x);
                if(!B[q]){B[q]=x;tags[q]=t;used[k++]=q;break;}
                x^=B[q];t^=tags[q];
            }
            if(!x)ker[d++]=t;
        }
        word v=y;unsigned u=0;
        while(v){
            int q=pivot(v);if(!B[q])break;
            v^=B[q];u^=tags[q];
        }
        if(!v){
            passed++;
            unsigned g=a^(a>>1);
            for(int r=0;r<(1<<d);r++){
                if(r)u^=ker[__builtin_ctz(r)];
                if(g<u && u<(u^g))printf("%u %u\n",g,u);
            }
        }
        while(k) B[used[--k]]=0;
    }
    printf("%u %u\n",(1u<<n)-1,passed);
}
