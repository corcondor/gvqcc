// Exact product search on random affine slices for 75 <= d <= 98.
// First eliminate the surplus columns on the high half of a projected
// target, then test the low 64 rows of the remaining columns. A singular
// projection is never accepted directly: solve the original system again.
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <immintrin.h>
typedef unsigned long long U;
typedef __uint128_t Z;
typedef __m512i V;
#define N 100
static U P[N][N],H[N][N],Q[N][N];
static inline U rnd(U *s){
    U z=(*s+=0x9e3779b97f4a7c15ULL);
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
}
static int bit(Z x){return (U)x?__builtin_ctzll((U)x):64+__builtin_ctzll((U)(x>>64));}
static inline U test(Z a,Z b,U M[][N]){
    U r=0;for(;a;a&=a-1)for(Z t=b;t;t&=t-1)r^=M[bit(a)][bit(t)];
    return r;
}
static int recover(int n,int *idx,Z a,U *l,U *h){
    Z piv[128],rep[128],seen=0;
    for(int j=0;j<n;j++){
        Z b=(Z)1<<idx[j];
        Z r=((Z)h[j]<<64)|l[j];
        while(r){
            Z z=r&-r;int k=bit(r);
            if(!(seen&z)){
                seen|=z;piv[k]=r;rep[k]=b;goto next;
            }
            r^=piv[k];b^=rep[k];
        }
        if(test(a,b,Q)){
            if(test(a,b,P)||test(a,b,H))abort();
            printf("%llx %llx %llx %llx\n",(U)a,(U)(a>>64),(U)b,(U)(b>>64));
            return 1;
        }
        next:;
    }
    return 0;
}
static V lp[N],hp[N];
static __attribute__((noinline,hot)) int check(int n,int r,U *l,U *h){
    V a[N],b[N];int dep=0;
    for(int j=0;j<n;j++){
        a[j]=_mm512_xor_si512(_mm512_set1_epi64(l[j]),lp[j]);
        b[j]=_mm512_xor_si512(_mm512_set1_epi64(h[j]),hp[j]);
    }
    for(int i=0;i<r;i++){
        V z=b[i],x=a[i];
        V y=_mm512_and_si512(z,_mm512_sub_epi64(_mm512_setzero_si512(),z));
        dep|=_mm512_cmpeq_epi64_mask(z,_mm512_setzero_si512());
        for(int j=i+1;j<n;j++){
            __mmask8 mask=_mm512_test_epi64_mask(b[j],y);
            a[j]=_mm512_mask_xor_epi64(a[j],mask,a[j],x);
            b[j]=_mm512_mask_xor_epi64(b[j],mask,b[j],z);
        }
    }
    for(int i=r;i<n;i++){
        V x=a[i],y=_mm512_and_si512(x,_mm512_sub_epi64(_mm512_setzero_si512(),x));
        dep|=_mm512_cmpeq_epi64_mask(x,_mm512_setzero_si512());
        for(int j=i+1;j<n;j++)a[j]=_mm512_mask_xor_epi64(a[j],_mm512_test_epi64_mask(a[j],y),a[j],x);
    }
    return dep;
}
int main(){
    U seed,iters;
    int d,m;
    if(scanf("%d%d%llu%llx",&d,&m,&iters,&seed)!=4||d<75||d>98||m>128||m-d<14)return 2;
    for(int i=0;i<d;i++)for(int j=0;j<d;j++)if(scanf("%llx%llx",P[i]+j,H[i]+j)!=2)return 2;
    for(int i=0;i<d;i++)for(int j=0;j<d;j++)if(scanf("%llx",Q[i]+j)!=1)return 2;
    int n=d-2,idx[N],r=n-56;
    for(int i=0;i<=n;i++)idx[i]=i+1;
    for(int i=n;i>0;i--){
        int k=rnd(&seed)%(i+1);
        int t=idx[i];idx[i]=idx[k];idx[k]=t;
    }
    Z a=rnd(&seed);a|=(Z)rnd(&seed)<<64;a=(a&(((Z)1<<d)-2))|((Z)1<<idx[n]);
    U l[N],h[N],ld[N][N],hd[N][N];Z hm[8]={0};
    for(int k=0;k<8;k++)
        for(int i=0;i<3;i++)if(k>>i&1)hm[k]|=(Z)1<<idx[i];
    for(int j=0;j<n;j++){
        Z b=(Z)1<<idx[j];
        l[j]=test(a,b,P);h[j]=test(a,b,H);
        U v[8],u[8];
        for(int k=0;k<8;k++){v[k]=test(hm[k],b,P);u[k]=test(hm[k],b,H);}
        lp[j]=_mm512_loadu_si512(v);hp[j]=_mm512_loadu_si512(u);
        for(int i=0;i<n;i++){
            ld[i][j]=P[idx[i]][idx[j]];hd[i][j]=H[idx[i]][idx[j]];
        }
    }
    for(U t=0;t<iters;t+=8){
        if(t){
            int i=__builtin_ctzll(t);
            a^=(Z)1<<idx[i];
            for(int j=0;j<n;j++){l[j]^=ld[i][j];h[j]^=hd[i][j];}
        }
        int bits=check(n,r,l,h);
        for(;bits;bits&=bits-1){
            int k=__builtin_ctz(bits);U lo[N],hi[N];
            for(int j=0;j<n;j++){
                lo[j]=l[j]^((U*)(lp+j))[k];hi[j]=h[j]^((U*)(hp+j))[k];
            }
            if(recover(n,idx,a^hm[k],lo,hi))return 0;
        }
    }
    return 0;
}
