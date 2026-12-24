// Enumerate the small-fiber interpolation equations for exactly 94 mixed products.
// A row packs 94 bits of hu, 94 bits of hv, and a 30-bit linear output.
// Input protocol follows solve_s2_omp.c from gvqcc PR 697. The old trial limit
// and seed are parsed but unused. Search all assignments to the first 34
// coordinates in U,K order, fixing excess coordinates to zero.
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <omp.h>
#if defined(__AVX512F__) && defined(__AVX2__)
#include <immintrin.h>
#define FAST_BLOCK 1
#else
#define FAST_BLOCK 0
#endif

enum { MIXED=94, CAP=34, INNER=9, SIDE=1<<INNER, SLICE=16 };
typedef unsigned long long U;
typedef unsigned W;
typedef struct {U a,b,c,d; W h;} Row;
static Row base,delta[128];
static W t[MIXED],target,constant,linear[CAP],quad[CAP][CAP];
static int nU,nK,n;

static inline Row plus(Row p,Row q){
    return (Row){p.a^q.a,p.b^q.b,p.c^q.c,p.d^q.d,p.h^q.h};
}

static W value(Row r){
    W z=r.h;
    for(U u=r.a&r.c;u;u&=u-1)z^=t[__builtin_ctzll(u)];
    for(U v=r.b&r.d;v;v&=v-1)z^=t[64+__builtin_ctzll(v)];
    return z;
}

static W eval(U x){
    W z=constant;
    while(x){
        int i=__builtin_ctzll(x);
        x&=x-1;
        z^=linear[i];
        for(U v=x;v;v&=v-1)z^=quad[i][__builtin_ctzll(v)];
    }
    return z;
}

// The output order for a parallel run is immaterial. Each word is checked
// against the original formula, independently of the finite differences.
static void emit(U x){
    Row q=base;
    for(U y=x;y;y&=y-1)q=plus(q,delta[__builtin_ctzll(y)]);
    if(value(q)!=target){
        fputs("Interpolation consistency error\n",stderr);
        abort();
    }
    U um=nU<64 ? x&((1ULL<<nU)-1) : x;
    U km=nU<64 ? x>>nU : 0;
    printf("%llx %llx\n",um,km);exit(0);
}

static U parity[2*SIDE][8] __attribute__((aligned(64)));
static U inner_eval[SLICE][8] __attribute__((aligned(64)));
static uint16_t delta_index[CAP][SLICE] __attribute__((aligned(32)));

static void prepare(void){
    // parity[r][j] equals a mask of the 64 j-th block lanes having
    // inner product with r equal to the complement of bit 9 of r.
    for(int r=0;r<2*SIDE;r++)
        for(int k=0;k<SIDE;k++){
            int b=__builtin_parity(r&k)^(r>>INNER)^1;
            parity[r][k>>6]|=(U)b<<(k&63);
        }
    for(int k=0;k<SIDE;k++){
        W z=eval(k)^constant;
        for(int j=0;j<SLICE;j++)inner_eval[j][k>>6]|=(U)((z>>j)&1)<<(k&63);
    }
    for(int i=INNER;i<n;i++)
        for(int h=0;h<INNER;h++)
            for(int j=0;j<SLICE;j++)
                delta_index[i][j]|=((quad[i][h]>>j)&1)<<h;
}

static U enumerate(void){
    U count=0;
    if(n<=INNER){
        for(U k=0;k<(1ULL<<n);k++)if(!eval(k)){emit(k);count++;}
        return count;
    }
    prepare();
    U blocks=1ULL<<(n-INNER);
    #pragma omp parallel reduction(+:count)
    {
        U id=omp_get_thread_num(),nt=omp_get_num_threads();
        U lo=blocks*id/nt,hi=blocks*(id+1)/nt;
        U x=(lo^(lo>>1))<<INNER;
        W rhs=eval(x),grad[CAP];
        uint16_t ix[SLICE] __attribute__((aligned(32)))={0};
        for(int i=INNER;i<n;i++){
            grad[i]=linear[i];
            for(U y=x;y;y&=y-1)grad[i]^=quad[i][__builtin_ctzll(y)];
            if(x>>i&1)for(int j=0;j<SLICE;j++)ix[j]^=delta_index[i][j];
        }
        for(U block=lo;block<hi;block++){
            // Outer assignments are in Gray order. One flip toggles the
            // constant, the gradient, and the slice of mixed coefficients.
            if(block!=lo){
                int i=INNER+__builtin_ctzll(block);
                x^=1ULL<<i;
                rhs^=grad[i];
                for(int j=INNER;j<n;j++)grad[j]^=quad[i][j];
                for(int j=0;j<SLICE;j++)ix[j]^=delta_index[i][j];
            }
            U lanes[8] __attribute__((aligned(64)));
#if FAST_BLOCK
            __m512i alive=_mm512_set1_epi32(-1);
            for(int j=0;j<SLICE;j++){
                unsigned p=ix[j]|(((rhs>>j)&1)<<INNER);
                __m512i a=_mm512_load_si512(inner_eval[j]);
                __m512i b=_mm512_load_si512(parity[p]);
                alive=_mm512_and_si512(alive,_mm512_xor_si512(a,b));
                if((j==9||j==12)&&!_mm512_test_epi64_mask(alive,alive))break;
            }
            if(!_mm512_test_epi64_mask(alive,alive))continue;
            _mm512_store_si512(lanes,alive);
#else
            for(int k=0;k<8;k++)lanes[k]=~0ULL;
            for(int j=0;j<SLICE;j++){
                unsigned p=ix[j]|(((rhs>>j)&1)<<INNER);
                U any=0;
                for(int k=0;k<8;k++)any|=(lanes[k]&=inner_eval[j][k]^parity[p][k]);
                if(!any)break;
            }
#endif
            // The block filter checked 16 equations. Direct evaluation
            // handles the remaining output bits on the few survivors.
            for(int k=0;k<8;k++){
                for(U y=lanes[k];y;y&=y-1){
                    U sol=x|(64*k+__builtin_ctzll(y));
                    if(!eval(sol)){emit(sol);exit(0);}
                }
            }
        }
    }
    return count;
}

static int read_row(Row *r,int full){
    if(full){
        if(scanf("%llx%llx%llx%llx%x",&r->a,&r->b,&r->c,&r->d,&r->h)!=5)return 0;
    }else if(scanf("%llx%llx%x",&r->c,&r->d,&r->h)!=3)return 0;
    return (r->b|r->d)<(1ULL<<(MIXED-64));
}

int main(void){
    U old_limit,old_seed;
    if(scanf("%d%d%llu%llx",&nU,&nK,&old_limit,&old_seed)!=4)return 1;
    if(nU<0||nU>64||nK<0||nK>64)return 1;
    if(scanf("%x",&target)!=1||!read_row(&base,1))return 1;
    for(int i=0;i<MIXED;i++)if(scanf("%x",t+i)!=1)return 1;
    for(int i=0;i<nU+nK;i++)if(!read_row(&delta[i],i<nU))return 1;
    n=nU+nK;
    if(n>CAP)n=CAP;
    constant=value(base)^target;
    for(int i=0;i<n;i++){
        linear[i]=value(plus(base,delta[i]))^target^constant;
        for(int j=0;j<i;j++){
            W w=value(plus(plus(base,delta[i]),delta[j]))^target;
            quad[i][j]=quad[j][i]=w^linear[i]^linear[j]^constant;
        }
    }
    return enumerate()?0:2;
}
