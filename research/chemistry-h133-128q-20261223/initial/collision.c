// Random left controls, exact paired right-control kernel over GF(2).
// Input: n m trials seed, n*n pairs Plo Phi, n*n single Q words.
// Plo(a,b)==Plo(c,d)!=0, Phi(a,b)==0, Q(a,b)!=Q(c,d).
// As in target_step_omp.c, the P and Q matrices have n rows of n entries.
// m is metadata only. Both halves of P are always used, even when m<=64.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdatomic.h>
#include <omp.h>
#ifdef __AVX512F__
#include <immintrin.h>
#endif

typedef unsigned long long U;
enum { MAX=32 };
static U L[MAX][MAX] __attribute__((aligned(64)));
static U H[MAX][MAX] __attribute__((aligned(64)));
static U Q[MAX][MAX] __attribute__((aligned(64)));
static int n;
static U valid;
static atomic_int found;
static U out[4];

static inline U next(U *x){
    U z=(*x+=0x9e3779b97f4a7c15ULL);
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
}

static inline U bilinear(U a,U b,U mat[][MAX]){
    U x=0;
    for(;a;a&=a-1){
        U *row=mat[__builtin_ctzll(a)];
        for(U t=b;t;t&=t-1)x^=row[__builtin_ctzll(t)];
    }
    return x;
}

// Form columns, skipping the lowest set bit of each left control.
static inline void columns(U a, U *lo, U *hi){
    for(int j=0;j<MAX;j++){
        lo[j]=0;
        if(hi)hi[j]=0;
    }
    for(U t=a;t;t&=t-1){
        int i=__builtin_ctzll(t);
        for(int j=0;j<MAX;j++){
            lo[j]^=L[i][j];
            if(hi)hi[j]^=H[i][j];
        }
    }
    int sk=__builtin_ctzll(a)-1;
    lo[sk]=lo[n-2];
    if(hi)hi[sk]=hi[n-2];
}

#ifdef __AVX512F__
// Rank-only forward pass. At most n-2 columns carry nonzero high bits.
// Earlier columns need not be preserved since a hit is recomputed below.
static inline int possible(U a,U c){
    int k=n-2;
    U lo[2*MAX] __attribute__((aligned(64)))={0};
    U hi[MAX] __attribute__((aligned(64)));
    columns(a,lo,hi);
    columns(c,lo+k,NULL);
    for(int i=0;i<2*k;i++){
        U y=i<k?hi[i]:0,x=lo[i];
        __m512i vx=_mm512_set1_epi64(x);
        if(y){
            __m512i vy=_mm512_set1_epi64(y),bit=_mm512_set1_epi64(y&-y);
            for(int j=(i+1)&~7;j<k;j+=8){
                __m512i h=_mm512_load_si512(hi+j),l=_mm512_load_si512(lo+j);
                __mmask8 mask=_mm512_test_epi64_mask(h,bit);
                _mm512_store_si512(hi+j,_mm512_mask_xor_epi64(h,mask,h,vy));
                // Block rounding can include c columns, where the high part must be zero.
                if(j+8>k)mask&=(1u<<(k-j))-1;
                _mm512_store_si512(lo+j,_mm512_mask_xor_epi64(l,mask,l,vx));
            }
        }else if(x){
            __m512i bit=_mm512_set1_epi64(x&-x);
            for(int j=(i+1)&~7;j<2*k;j+=8){
                __m512i l=_mm512_load_si512(lo+j);
                __mmask8 mask=_mm512_test_epi64_mask(l,bit);
                _mm512_store_si512(lo+j,_mm512_mask_xor_epi64(l,mask,l,vx));
            }
        }else return 1;
    }
    return 0;
}
#endif

typedef struct { U lo,hi,comb,first,q; } Col;
static inline int extract(U a,U c,U *b,U *d){
    Col piv[128];
    U used[2]={0,0},one=0,two=0;
    for(int side=0;side<2;side++){
        U left=side?c:a;
        for(U t=valid^(left&-left);t;t&=t-1){
            int j=__builtin_ctzll(t);
            Col v={0,0,1ULL<<(side*n+j),0,0};
            for(U y=left;y;y&=y-1){
                int i=__builtin_ctzll(y);
                v.lo^=L[i][j-1];
                if(!side)v.hi^=H[i][j-1];
                v.q^=Q[i][j];
            }
            if(!side)v.first=v.lo;
            while(v.hi||v.lo){
                int upper=!!v.hi;
                U z=upper?v.hi:v.lo,bit=z&-z;
                int p=64*upper+__builtin_ctzll(z);
                if(!(used[upper]&bit)){
                    used[upper]|=bit;
                    piv[p]=v;
                    goto next_column;
                }
                v.lo^=piv[p].lo;
                v.hi^=piv[p].hi;
                v.comb^=piv[p].comb;
                v.first^=piv[p].first;
                v.q^=piv[p].q;
            }
            if(v.first && v.q)one=two=v.comb;
            else if(v.first)one=v.comb;
            else if(v.q)two=v.comb;
            // Two kernel basis vectors may satisfy the two inequalities
            // separately. Their sum then satisfies both at once.
            if(one&&two){
                U pair=one==two?one:(one^two);
                *b=pair&valid;
                *d=pair>>n;
                return 1;
            }
next_column:;
        }
    }
    return 0;
}

int main(void){
    int m;
    U trials,seed;
    if(scanf("%d%d%llu%llx",&n,&m,&trials,&seed)!=4 || n<3 || n>31)return 1;
    valid=(1ULL<<n)-2;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        U x,y;
        if(scanf("%llx%llx",&x,&y)!=2)return 1;
        if(j){L[i][j-1]=x; H[i][j-1]=y;}
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)
        if(scanf("%llx",&Q[i][j])!=1)return 1;
    #pragma omp parallel
    {
        U id=omp_get_thread_num(), nt=omp_get_num_threads();
        U rng=seed^((id+1)*0x9e3779b97f4a7c15ULL);
        for(U it=id;it<trials;it+=nt){
            if(atomic_load_explicit(&found,memory_order_relaxed))break;
            U a,c,b,d;
            do a=next(&rng)&valid;while(!a);
            do c=next(&rng)&valid;while(!c);
#ifdef __AVX512F__
            if(!possible(a,c))continue;
#endif
            if(!extract(a,c,&b,&d))continue;
            U x=bilinear(a,b>>1,L);
            if(!x||x!=bilinear(c,d>>1,L)||bilinear(a,b>>1,H)||
                 bilinear(a,b,Q)==bilinear(c,d,Q))abort();
            if(!atomic_exchange(&found,1)){
                out[0]=a; out[1]=b; out[2]=c; out[3]=d;
            }
            break;
        }
    }
    if(atomic_load(&found))printf("%llx %llx %llx %llx\n",out[0],out[1],out[2],out[3]);
    return 0;
}
