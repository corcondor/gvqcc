// Eight independent small bootstrap systems per AVX512 vector.
// Restrict to one affine slice in each run. Every reported product is
// checked again against the original two bilinear maps.
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <immintrin.h>
typedef unsigned long long U;
#define MAX 64
static U P[MAX][MAX],Q[MAX][MAX];
static inline U rnd(U *s){
    U z=(*s+=0x9e3779b97f4a7c15ULL);
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
}
static inline U test(U a,U b,U M[][MAX]){
    U r=0;
    for(;a;a&=a-1)
      for(U t=b;t;t&=t-1)r^=M[__builtin_ctzll(a)][__builtin_ctzll(t)];
    return r;
}
static int recover(int d,int sk,U a){
    U piv[MAX],rep[MAX],seen=0;
    for(int j=1;j<d;j++)if(j!=sk){
        U b=1ULL<<j;
        U r=test(a,b,P);
        while(r){
            U bit=r&-r;
            int k=__builtin_ctzll(r);
            if(!(seen&bit)){
                seen|=bit;piv[k]=r;rep[k]=b;
                goto next;
            }
            r^=piv[k];b^=rep[k];
        }
        if(test(a,b,Q)){
            if(test(a,b,P))abort();
            printf("%llx 0 %llx 0\n",a,b);return 1;
        }
        next:;
    }
    return 0;
}
typedef __m512i V;
static V patch[MAX];
static int __attribute__((always_inline)) inline check(const U *base,int n){
    V c[MAX];
    for(int j=0;j<n;j++)c[j]=_mm512_xor_si512(_mm512_set1_epi64(base[j]),patch[j]);
    int dep=0;
    for(int j=0;j<n;j++){
        V y=c[j],b=_mm512_and_si512(y,_mm512_sub_epi64(_mm512_setzero_si512(),y));
        dep|=_mm512_cmpeq_epi64_mask(y,_mm512_setzero_si512());
        for(int k=j+1;k<n;k++)c[k]=_mm512_mask_xor_epi64(c[k],_mm512_test_epi64_mask(c[k],b),c[k],y);
    }
    return dep;
}
#define DEF(K) static int __attribute__((noinline)) check##K(const U *b){return check(b,K);}
DEF(29) DEF(30) DEF(31) DEF(32) DEF(33)
int main(){
    U seed,iters,hi;
    int d,m;
    if(scanf("%d%d%llu%llx",&d,&m,&iters,&seed)!=4||d<6||d>58||m>64)return 2;
    for(int i=0;i<d;i++)for(int j=0;j<d;j++)if(scanf("%llx%llx",P[i]+j,&hi)!=2||hi)return 2;
    for(int i=0;i<d;i++)for(int j=0;j<d;j++)if(scanf("%llx",Q[i]+j)!=1)return 2;
    int n=d-2,idx[MAX];
    for(int i=0;i<=n;i++)idx[i]=i+1;
    for(int i=n;i>0;i--){
        int k=rnd(&seed)%(i+1);
        int t=idx[i];idx[i]=idx[k];idx[k]=t;
    }
    int sk=idx[n];
    U a=(rnd(&seed)&((1ULL<<d)-2))|(1ULL<<sk);
    U base[MAX],delta[MAX][MAX],hm[8]={0};
    for(int k=0;k<8;k++)
      for(int i=0;i<3;i++)if(k>>i&1)hm[k]|=1ULL<<idx[i];
    for(int j=0;j<n;j++){
        U b=1ULL<<idx[j];
        base[j]=test(a,b,P);
        U v[8];
        for(int k=0;k<8;k++)v[k]=test(hm[k],b,P);
        patch[j]=_mm512_loadu_si512(v);
        for(int i=0;i<n;i++)delta[i][j]=P[idx[i]][idx[j]];
    }
    if(iters>(1ULL<<n))iters=1ULL<<n;
    for(U t=0;t<iters;t+=8){
        if(t){
            int i=__builtin_ctzll(t);a^=1ULL<<idx[i];
            for(int j=0;j<n;j++)base[j]^=delta[i][j];
        }
        int bits;
        switch(n){
#define CHOOSE(K) case K:bits=check##K(base);break;
           CHOOSE(29) CHOOSE(30) CHOOSE(31) CHOOSE(32) CHOOSE(33)
           default:bits=check(base,n);break;
        }
        for(;bits;bits&=bits-1)if(recover(d,sk,a^hm[__builtin_ctz(bits)]))return 0;
    }
    return 0;
}
