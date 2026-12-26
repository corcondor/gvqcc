#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <immintrin.h>
#include <omp.h>

// Ultra-fast Algebraic Fiber-Decomposed Stage 3A Solver (AVX2 + OpenMP):
// Solves:
//   phi(a_ker & b_U) ^ d1 * phi(a_ker & p1) ^ c1 * phi(p1 & b_U)
//     == t_hi ^ phi(a0(t) & b_U) ^ d1 * phi(a0(t) & p1)
// where a = a0(t) ^ a_ker + c1*p1 + p2, b = b0(t) ^ b_ker + d1*p1 + p3,
// a_ker in K_p3 (dim nK3 ~ 60), b_ker in K_p2 (dim nK2 ~ 55), t in affine slice (2^nT ~ 1024).
// On the recorded 72-dimensional seeds the gap is 87 - 60 = 27.
// Finds up to n_want linearly independent targets t in T_in_sq in a single run!

static int nK3, nK2, nT, n_want;
static long long max_trials;
static uint64_t seed_in;

static uint64_t PK3K2_lo[128][128] __attribute__((aligned(64)));
static uint64_t PK3K2_hi[128][128] __attribute__((aligned(64)));
static uint64_t Pp1K2_lo[128], Pp1K2_hi[128];
static uint64_t PK3p1_lo[128], PK3p1_hi[128];

static uint64_t thi_lo[32], thi_hi[32];
static uint64_t Pa0p1_lo[32], Pa0p1_hi[32];
static uint64_t PK3b0_lo[32][128], PK3b0_hi[32][128];
static uint64_t Pp1b0_lo[32], Pp1b0_hi[32];
static uint64_t Pa0K2_lo[32][128], Pa0K2_hi[32][128];
static uint64_t Pa0b0_lo[32][32], Pa0b0_hi[32][32];

// Linear basis of already-found target vectors (bit nT is always 1 for p23==1)
static _Atomic int n_found = 0;
static uint64_t t_basis[32];
static int n_basis = 0;

static int in_span(uint64_t x) {
    for (int i = 0; i < n_basis; i++) {
        uint64_t b = t_basis[i];
        int hi = 63 - __builtin_clzll(b);
        if ((x >> hi) & 1ULL) x ^= b;
    }
    return x == 0;
}

static void add_span(uint64_t x) {
    for (int i = 0; i < n_basis; i++) {
        uint64_t b = t_basis[i];
        int hi = 63 - __builtin_clzll(b);
        if ((x >> hi) & 1ULL) x ^= b;
    }
    if (x) {
        t_basis[n_basis++] = x;
        // Keep sorted descending by MSB
        for (int i = n_basis - 1; i > 0; i--) {
            if (__builtin_clzll(t_basis[i]) < __builtin_clzll(t_basis[i - 1])) {
                uint64_t tmp = t_basis[i]; t_basis[i] = t_basis[i - 1]; t_basis[i - 1] = tmp;
            }
        }
    }
}

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

#ifdef __AVX512F__
// A solution must survive every linear projection. Test the low 64 rows,
// then, for the survivors only, XOR the high rows into a second projection.
// Neither test can discard a solution. The original 128-bit system is solved
// from scratch on every surviving candidate.
typedef __m512i V;
#define ELIM(v) v=_mm512_mask_xor_epi64(v,_mm512_test_epi64_mask(v,bit),v,x)
#define COL7 ELIM(c7)
#define COL6 ELIM(c6); COL7
#define COL5 ELIM(c5); COL6
#define COL4 ELIM(c4); COL5
#define COL3 ELIM(c3); COL4
#define COL2 ELIM(c2); COL3
#define COL1 ELIM(c1); COL2
#define COL0 ELIM(c0); COL1
#define STEP(i,j) do { \
    V x=_mm512_permutexvar_epi64(_mm512_set1_epi64(j),c##i); \
    V bit=_mm512_and_si512(x,_mm512_sub_epi64(_mm512_setzero_si512(),x)); \
    COL##i; } while(0)
#define SEVEN(i) STEP(i,0); STEP(i,1); STEP(i,2); STEP(i,3); STEP(i,4); STEP(i,5); STEP(i,6)
#define EIGHT(i) SEVEN(i); STEP(i,7)
#define LOAD(i) V c##i=_mm512_load_si512(v+8*i)
static int __attribute__((noinline,hot)) projected(const uint64_t *v){
    LOAD(0); LOAD(1); LOAD(2); LOAD(3); LOAD(4); LOAD(5); LOAD(6); LOAD(7);
    EIGHT(0); EIGHT(1); EIGHT(2); EIGHT(3); EIGHT(4); EIGHT(5); EIGHT(6); SEVEN(7);
    return !(_mm512_test_epi64_mask(c7,c7)&128);
}
static inline int filter(uint64_t *lo,uint64_t *hi,int m){
    uint64_t tmp[64] __attribute__((aligned(64)));
    for(int i=0;i<64;i++)tmp[i]=lo[i];
    tmp[m]=0;
    tmp[63]=lo[m];
    if(!projected(tmp))return 0;
    for(int i=0;i<64;i++)tmp[i]^=hi[i];
    tmp[m]=0;
    tmp[63]=lo[m]^hi[m];
    return projected(tmp);
}
#endif
#ifdef __AVX512F__
// One lane per right-control mask. Within an eight-lane block the masks
// differ by the three lowest Gray bits, so only the common base changes.
#define CHANGE(v,x,b) v=_mm512_mask_xor_epi64(v,_mm512_test_epi64_mask(v,b),v,x)
#define BSTEP(k) V b##k=_mm512_and_si512(x##k,_mm512_sub_epi64(_mm512_setzero_si512(),x##k))
#define CH(k,i) CHANGE(x##i,x##k,b##k)
#define DO(k) CHANGE(y0,x##k,b##k); CHANGE(y1,x##k,b##k); CHANGE(y2,x##k,b##k); CHANGE(y3,x##k,b##k); \
    CHANGE(y4,x##k,b##k); CHANGE(y5,x##k,b##k); CHANGE(y6,x##k,b##k); CHANGE(y7,x##k,b##k)
#define LANE(k) V x##k=c[i+k]
#define TAIL(k) V y##k=c[j+k]
#define STORE(k) c[j+k]=y##k
static int __attribute__((hot,noinline)) projection8(const uint64_t *lo, const V *delta, int m){
    V c[64];
    for(int j=0;j<64;j++)
        c[j]=_mm512_xor_si512(_mm512_set1_epi64(lo[j]),delta[j]);
    c[63]=c[m];
    if(m!=63)c[m]=_mm512_setzero_si512();
    for(int i=0;i<64;i+=8){
        LANE(0); LANE(1); LANE(2); LANE(3); LANE(4); LANE(5); LANE(6); LANE(7);
        BSTEP(0); CH(0,1); CH(0,2); CH(0,3); CH(0,4); CH(0,5); CH(0,6); CH(0,7);
        BSTEP(1); CH(1,2); CH(1,3); CH(1,4); CH(1,5); CH(1,6); CH(1,7);
        BSTEP(2); CH(2,3); CH(2,4); CH(2,5); CH(2,6); CH(2,7);
        BSTEP(3); CH(3,4); CH(3,5); CH(3,6); CH(3,7);
        BSTEP(4); CH(4,5); CH(4,6); CH(4,7);
        BSTEP(5); CH(5,6); CH(5,7);
        BSTEP(6); CH(6,7);
        if(i==56)return _mm512_cmpeq_epi64_mask(x7,_mm512_setzero_si512());
        BSTEP(7);
        for(int j=i+8;j<64;j+=8){
            TAIL(0); TAIL(1); TAIL(2); TAIL(3); TAIL(4); TAIL(5); TAIL(6); TAIL(7);
            DO(0); DO(1); DO(2); DO(3); DO(4); DO(5); DO(6); DO(7);
            STORE(0); STORE(1); STORE(2); STORE(3); STORE(4); STORE(5); STORE(6); STORE(7);
        }
    }
    __builtin_unreachable();
}
#endif

int main(void) {
    if (scanf("%d %d %d %d %lld %llx", &nK3, &nK2, &nT, &n_want, &max_trials, (unsigned long long*)&seed_in) != 6) return 1;
    memset(PK3K2_lo, 0, sizeof(PK3K2_lo));
    memset(PK3K2_hi, 0, sizeof(PK3K2_hi));
    unsigned long long lo, hi;
    for (int i = 0; i < nK2; i++) {
        for (int j = 0; j < nK3; j++) {
            if (scanf("%llx %llx", &lo, &hi) != 2) return 1;
            PK3K2_lo[i][j] = (uint64_t)lo; PK3K2_hi[i][j] = (uint64_t)hi;
        }
    }
    for (int i = 0; i < nK2; i++) {
        if (scanf("%llx %llx", &lo, &hi) != 2) return 1;
        Pp1K2_lo[i] = (uint64_t)lo; Pp1K2_hi[i] = (uint64_t)hi;
        // Store at column nK3 so Gray-code update covers cols 0..nK3 in one vector loop!
        PK3K2_lo[i][nK3] = (uint64_t)lo; PK3K2_hi[i][nK3] = (uint64_t)hi;
    }
    for (int j = 0; j < nK3; j++) {
        if (scanf("%llx %llx", &lo, &hi) != 2) return 1;
        PK3p1_lo[j] = (uint64_t)lo; PK3p1_hi[j] = (uint64_t)hi;
    }
    for (int q = 0; q <= nT; q++) {
        if (scanf("%llx %llx", &lo, &hi) != 2) return 1;
        thi_lo[q] = (uint64_t)lo; thi_hi[q] = (uint64_t)hi;
        if (scanf("%llx %llx", &lo, &hi) != 2) return 1;
        Pa0p1_lo[q] = (uint64_t)lo; Pa0p1_hi[q] = (uint64_t)hi;
        for (int j = 0; j < nK3; j++) {
            if (scanf("%llx %llx", &lo, &hi) != 2) return 1;
            PK3b0_lo[q][j] = (uint64_t)lo; PK3b0_hi[q][j] = (uint64_t)hi;
        }
        if (scanf("%llx %llx", &lo, &hi) != 2) return 1;
        Pp1b0_lo[q] = (uint64_t)lo; Pp1b0_hi[q] = (uint64_t)hi;
        for (int i = 0; i < nK2; i++) {
            if (scanf("%llx %llx", &lo, &hi) != 2) return 1;
            Pa0K2_lo[q][i] = (uint64_t)lo; Pa0K2_hi[q][i] = (uint64_t)hi;
        }
        for (int q2 = 0; q2 <= nT; q2++) {
            if (scanf("%llx %llx", &lo, &hi) != 2) return 1;
            Pa0b0_lo[q][q2] = (uint64_t)lo; Pa0b0_hi[q][q2] = (uint64_t)hi;
        }
    }

    int M = nK3 + 1;        // number of LHS columns (K_p3 + c1)
    int N_ROWS = M + 1;     // M cols + 1 rhs at index M
    int N_VEC = (N_ROWS + 3) & ~3;
    uint64_t mask_k2 = (nK2 >= 64) ? ~0ULL : ((1ULL << nK2) - 1ULL);
    uint64_t mask_t = (nT > 0) ? ((1ULL << nT) - 1ULL) : 0ULL;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int nthreads = omp_get_num_threads();
        uint64_t rng = seed_in ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL);

        uint64_t rlo[128] __attribute__((aligned(64)));
        uint64_t rhi[128] __attribute__((aligned(64)));
        uint64_t wlo[128] __attribute__((aligned(64)));
        uint64_t whi[128] __attribute__((aligned(64)));
        uint64_t cur_a0K2_lo[128], cur_a0K2_hi[128];
        uint64_t piv_lo[128], piv_hi[64], comb_lo[128], comb_hi[128];

        long long my_iters = (max_trials + nthreads - 1) / nthreads;
        const long long RETARGET = 2000000LL;

        uint64_t t_mask = 0, b_mask = 0;
        int d1 = 0;
#ifdef __AVX512F__
        int batched=M<=63 && nK2>=21;
        V delta[64];
        int alive=0;
#endif

        for (long long it = 0; it < my_iters; it++) {
            if (__builtin_expect(n_found >= n_want, 0)) break;

            if ((it % RETARGET) == 0) {
                // Pick a fresh random t_mask not already in span(found)
                for (int tries = 0; tries < 64; tries++) {
                    t_mask = splitmix64(&rng) & mask_t;
                    uint64_t full_t = (1ULL << nT) | t_mask;
                    int available;
                    #pragma omp critical
                    { available = !in_span(full_t); }
                    if (available) break;
                }
                d1 = (int)(splitmix64(&rng) & 1ULL);
                b_mask = splitmix64(&rng) & mask_k2;

                // S(t) = {0} U {r+1 : (t_mask >> r) & 1}
                int S[33], ns = 0;
                S[ns++] = 0;
                for (int r = 0; r < nT; r++) if ((t_mask >> r) & 1ULL) S[ns++] = r + 1;

                memset(rlo, 0, sizeof(rlo));
                memset(rhi, 0, sizeof(rhi));
                // 1. Initialize cols 0..nK3-1 from b0(t) + d1*p1 + b_mask
                for (int s = 0; s < ns; s++) {
                    int q = S[s];
                    for (int j = 0; j < nK3; j++) {
                        rlo[j] ^= PK3b0_lo[q][j];
                        rhi[j] ^= PK3b0_hi[q][j];
                    }
                    rlo[nK3] ^= Pp1b0_lo[q];
                    rhi[nK3] ^= Pp1b0_hi[q];
                    rlo[M] ^= thi_lo[q];
                    rhi[M] ^= thi_hi[q];
                    if (d1) {
                        rlo[M] ^= Pa0p1_lo[q];
                        rhi[M] ^= Pa0p1_hi[q];
                    }
                }
                if (d1) {
                    for (int j = 0; j < nK3; j++) {
                        rlo[j] ^= PK3p1_lo[j];
                        rhi[j] ^= PK3p1_hi[j];
                    }
                }
                for (int s1 = 0; s1 < ns; s1++) {
                    for (int s2 = 0; s2 < ns; s2++) {
                        rlo[M] ^= Pa0b0_lo[S[s1]][S[s2]];
                        rhi[M] ^= Pa0b0_hi[S[s1]][S[s2]];
                    }
                }
                for (int i = 0; i < nK2; i++) {
                    uint64_t alo_i = 0, ahi_i = 0;
                    for (int s = 0; s < ns; s++) {
                        alo_i ^= Pa0K2_lo[S[s]][i];
                        ahi_i ^= Pa0K2_hi[S[s]][i];
                    }
                    cur_a0K2_lo[i] = alo_i;
                    cur_a0K2_hi[i] = ahi_i;
                    if ((b_mask >> i) & 1ULL) {
                        for (int j = 0; j <= nK3; j++) {
                            rlo[j] ^= PK3K2_lo[i][j];
                            rhi[j] ^= PK3K2_hi[i][j];
                        }
                        rlo[M] ^= alo_i;
                        rhi[M] ^= ahi_i;
                    }
                }
#ifdef __AVX512F__
                if(batched){
                    for(int j=0;j<64;j++){
                        uint64_t z[8]={0};
                        for(int k=1;k<8;k++){
                            int bit=__builtin_ctz(k);
                            z[k]=z[k-1]^(j==M?cur_a0K2_lo[bit]:PK3K2_lo[bit][j]);
                        }
                        delta[j]=_mm512_loadu_si512(z);
                    }
                }
#endif
                for (int j = 0; j < N_VEC; j += 4) {
                    _mm256_store_si256((__m256i*)(wlo + j), _mm256_load_si256((const __m256i*)(rlo + j)));
                    _mm256_store_si256((__m256i*)(whi + j), _mm256_load_si256((const __m256i*)(rhi + j)));
                }
            } else {
                // 1-bit Gray-code flip of b_mask!
                int i = (int)(splitmix64(&rng) % (uint64_t)nK2);
#ifdef __AVX512F__
                if(batched)i=__builtin_ctzll(it%RETARGET);
#endif
                b_mask ^= (1ULL << i);
                const uint64_t *plo_i = PK3K2_lo[i], *phi_i = PK3K2_hi[i];
                for (int j = 0; j < N_VEC; j += 4) {
                    __m256i rl = _mm256_xor_si256(_mm256_load_si256((const __m256i*)(rlo + j)),
                                                  _mm256_load_si256((const __m256i*)(plo_i + j)));
                    __m256i rh = _mm256_xor_si256(_mm256_load_si256((const __m256i*)(rhi + j)),
                                                  _mm256_load_si256((const __m256i*)(phi_i + j)));
                    _mm256_store_si256((__m256i*)(rlo + j), rl);
                    _mm256_store_si256((__m256i*)(wlo + j), rl);
                    _mm256_store_si256((__m256i*)(rhi + j), rh);
                    _mm256_store_si256((__m256i*)(whi + j), rh);
                }
                // Update rhs (index M)
                rlo[M] ^= cur_a0K2_lo[i];
                rhi[M] ^= cur_a0K2_hi[i];
                wlo[M] = rlo[M];
                whi[M] = rhi[M];
            }

#ifdef __AVX512F__
            if(batched){
                if(!(it&7))alive=projection8(rlo,delta,M);
                if(!((alive>>(it&7))&1))continue;
                uint64_t tmp[64] __attribute__((aligned(64)));
                for(int j=0;j<64;j++)tmp[j]=rlo[j]^rhi[j];
                tmp[M]=0;
                tmp[63]=rlo[M]^rhi[M];
                if(!projected(tmp))continue;
                goto full_reconstruction;
            }
            if(M<=63){
                if(!filter(rlo,rhi,M))continue;
                goto full_reconstruction;
            }
#endif
            // Fast AVX2 forward elimination of cols 0..M-1 against 0..M (including rhs at M)!
            for (int k = 0; k < M; k++) {
                uint64_t xhi = whi[k];
                uint64_t xlo = wlo[k];
                if (xhi) {
                    int b = __builtin_ctzll(xhi);
                    __m256i bit_v = _mm256_set1_epi64x(1ULL << b);
                    __m256i phi_v = _mm256_set1_epi64x(xhi);
                    __m256i plo_v = _mm256_set1_epi64x(xlo);
                    for (int j = (k + 1) & ~3; j < N_ROWS; j += 4) {
                        __m256i vh = _mm256_load_si256((const __m256i*)(whi + j));
                        __m256i msk = _mm256_cmpeq_epi64(_mm256_and_si256(vh, bit_v), bit_v);
                        __m256i vl = _mm256_load_si256((const __m256i*)(wlo + j));
                        _mm256_store_si256((__m256i*)(whi + j), _mm256_xor_si256(vh, _mm256_and_si256(phi_v, msk)));
                        _mm256_store_si256((__m256i*)(wlo + j), _mm256_xor_si256(vl, _mm256_and_si256(plo_v, msk)));
                    }
                } else if (__builtin_expect(xlo != 0, 1)) {
                    int b = __builtin_ctzll(xlo);
                    __m256i bit_v = _mm256_set1_epi64x(1ULL << b);
                    __m256i plo_v = _mm256_set1_epi64x(xlo);
                    for (int j = (k + 1) & ~3; j < N_ROWS; j += 4) {
                        __m256i vl = _mm256_load_si256((const __m256i*)(wlo + j));
                        __m256i msk = _mm256_cmpeq_epi64(_mm256_and_si256(vl, bit_v), bit_v);
                        _mm256_store_si256((__m256i*)(wlo + j), _mm256_xor_si256(vl, _mm256_and_si256(plo_v, msk)));
                    }
                }
            }

            if (__builtin_expect((wlo[M] | whi[M]) != 0ULL, 1)) continue;

#ifdef __AVX512F__
full_reconstruction: ;
#endif
            // EXACT HIT!! Reconstruct (a_ker_mask, c1) from rlo[0..M], rhi[0..M]!
            uint64_t ulo = 0ULL, uhi = 0ULL;
            for (int j = 0; j < M; j++) {
                uint64_t xlo = rlo[j], xhi = rhi[j];
                uint64_t clo = (j < 64) ? (1ULL << j) : 0ULL;
                uint64_t chi = (j >= 64) ? (1ULL << (j - 64)) : 0ULL;
                while (xhi) {
                    int b = __builtin_ctzll(xhi);
                    uint64_t bit = 1ULL << b;
                    if (!(uhi & bit)) { piv_lo[64 + b] = xlo; piv_hi[b] = xhi; comb_lo[64 + b] = clo; comb_hi[64 + b] = chi; uhi |= bit; goto next_c; }
                    xlo ^= piv_lo[64 + b]; xhi ^= piv_hi[b]; clo ^= comb_lo[64 + b]; chi ^= comb_hi[64 + b];
                }
                while (xlo) {
                    int b = __builtin_ctzll(xlo);
                    uint64_t bit = 1ULL << b;
                    if (!(ulo & bit)) { piv_lo[b] = xlo; comb_lo[b] = clo; comb_hi[b] = chi; ulo |= bit; goto next_c; }
                    xlo ^= piv_lo[b]; clo ^= comb_lo[b]; chi ^= comb_hi[b];
                }
                next_c:;
            }
            uint64_t xlo = rlo[M], xhi = rhi[M];
            uint64_t slo = 0ULL, shi = 0ULL;
            while (xhi) {
                int b = __builtin_ctzll(xhi);
                uint64_t bit = 1ULL << b;
                if (!(uhi & bit)) break;
                xlo ^= piv_lo[64 + b]; xhi ^= piv_hi[b]; slo ^= comb_lo[64 + b]; shi ^= comb_hi[64 + b];
            }
            while (xlo) {
                int b = __builtin_ctzll(xlo);
                uint64_t bit = 1ULL << b;
                if (!(ulo & bit)) break;
                xlo ^= piv_lo[b]; slo ^= comb_lo[b]; shi ^= comb_hi[b];
            }
            if ((xlo | xhi) == 0ULL) {
                #pragma omp critical
                {
                    uint64_t full_t = (1ULL << nT) | t_mask;
                    if (n_found < n_want && !in_span(full_t)) {
                        add_span(full_t);
                        n_found++;
                        printf("%llx %d %llx %llx %llx\n",
                               (unsigned long long)t_mask, d1,
                               (unsigned long long)b_mask,
                               (unsigned long long)slo, (unsigned long long)shi);
                        fflush(stdout);
                    }
                }
                // Force immediate retarget on next iteration!
                it = ((it / RETARGET) + 1) * RETARGET - 1;
            }
        }
    }
    return 0;
}
