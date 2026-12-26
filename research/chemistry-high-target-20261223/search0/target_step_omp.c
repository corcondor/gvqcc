#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <immintrin.h>
#include <omp.h>

// Ultra-fast AVX2 + OpenMP bilinear targeter (aligned forward elimination, 0 inner branches):
// Given d <= 128, m <= 128 parity checks P[i][j] (128-bit = lo, hi), and Q[i][j] (64-bit),
// finds (a, b) != (0, 0) in GF(2)^d such that:
//   XOR_{i in a, j in b} P[i][j] == 0   AND   XOR_{i in a, j in b} Q[i][j] != 0.

static int d, m;
static long long max_trials;
static uint64_t seed_in;
static uint64_t Plo[128][136] __attribute__((aligned(64)));
static uint64_t Phi[128][136] __attribute__((aligned(64)));
static uint64_t Q[128][128];
static _Atomic int found = 0;
static uint64_t ans_alo, ans_ahi, ans_blo, ans_bhi;

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline uint64_t eval_q(uint64_t alo, uint64_t ahi, uint64_t blo, uint64_t bhi) {
    uint64_t res = 0;
    for (int half = 0; half < 2; half++) {
        uint64_t a = half ? ahi : alo;
        int base_i = half ? 64 : 0;
        while (a) {
            int i = base_i + __builtin_ctzll(a); a &= a - 1;
            uint64_t b0 = blo;
            while (b0) { int j = __builtin_ctzll(b0); b0 &= b0 - 1; res ^= Q[i][j]; }
            uint64_t b1 = bhi;
            while (b1) { int j = 64 + __builtin_ctzll(b1); b1 &= b1 - 1; res ^= Q[i][j]; }
        }
    }
    return res;
}

int main(void) {
    if (scanf("%d %d %lld %llx", &d, &m, &max_trials, (unsigned long long*)&seed_in) != 4) return 1;
    memset(Plo, 0, sizeof(Plo));
    memset(Phi, 0, sizeof(Phi));
    for (int i = 0; i < d; i++) {
        for (int j = 0; j < d; j++) {
            unsigned long long lo, hi;
            if (scanf("%llx %llx", &lo, &hi) != 2) return 1;
            // Shift column j -> j-1 for j >= 1 so wlo/whi copy is directly 32-byte aligned!
            if (j >= 1) {
                Plo[i][j - 1] = (uint64_t)lo;
                Phi[i][j - 1] = (uint64_t)hi;
            }
        }
    }
    for (int i = 0; i < d; i++) {
        for (int j = 0; j < d; j++) {
            unsigned long long q;
            if (scanf("%llx", &q) != 1) return 1;
            Q[i][j] = (uint64_t)q;
        }
    }

    int d1 = d - 1;          // number of columns j = 1..d-1
    int n = d - 2;           // number of columns after skipping idx_skip
    int d1_vec = (d1 + 7) & ~7;
    int has_hi = (m > 64);

    uint64_t mask_lo = (d >= 64) ? ~0ULL : ((1ULL << d) - 1ULL);
    uint64_t mask_hi = (d > 64) ? ((d == 128) ? ~0ULL : ((1ULL << (d - 64)) - 1ULL)) : 0ULL;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t rng = seed_in ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL);
        uint64_t rlo[136] __attribute__((aligned(64)));
        uint64_t rhi[136] __attribute__((aligned(64)));
        uint64_t wlo[136] __attribute__((aligned(64)));
        uint64_t whi[136] __attribute__((aligned(64)));
        uint64_t piv_lo[128], piv_hi[64], comb_lo[128], comb_hi[128];

        uint64_t alo = splitmix64(&rng) & mask_lo;
        uint64_t ahi = splitmix64(&rng) & mask_hi;
        alo &= ~1ULL;
        if (!alo && !ahi) alo = 2ULL;

        memset(rlo, 0, sizeof(rlo));
        memset(rhi, 0, sizeof(rhi));
        for (int i = 1; i < d; i++) {
            int set = (i < 64) ? ((alo >> i) & 1) : ((ahi >> (i - 64)) & 1);
            if (set) {
                for (int j = 0; j < d1; j++) { rlo[j] ^= Plo[i][j]; rhi[j] ^= Phi[i][j]; }
            }
        }

        long long nthreads = omp_get_num_threads();
        long long my_iters = (max_trials + nthreads - 1) / nthreads;

        for (long long it = 0; it < my_iters; it++) {
            if (__builtin_expect(found, 0)) break;
            if (it > 0) {
                int i = 1 + (int)(splitmix64(&rng) % (uint64_t)d1);
                if (i < 64) alo ^= (1ULL << i); else ahi ^= (1ULL << (i - 64));
                if (__builtin_expect(!alo && !ahi, 0)) {
                    int i2 = 1 + (int)(splitmix64(&rng) % (uint64_t)d1);
                    if (i2 < 64) alo ^= (1ULL << i2); else ahi ^= (1ULL << (i2 - 64));
                    for (int j = 0; j < d1_vec; j += 4) {
                        __m256i rl = _mm256_load_si256((const __m256i*)(rlo + j));
                        rl = _mm256_xor_si256(rl, _mm256_xor_si256(_mm256_load_si256((const __m256i*)(Plo[i] + j)),
                                                                    _mm256_load_si256((const __m256i*)(Plo[i2] + j))));
                        _mm256_store_si256((__m256i*)(rlo + j), rl);
                        if (has_hi) {
                            __m256i rh = _mm256_load_si256((const __m256i*)(rhi + j));
                            rh = _mm256_xor_si256(rh, _mm256_xor_si256(_mm256_load_si256((const __m256i*)(Phi[i] + j)),
                                                                        _mm256_load_si256((const __m256i*)(Phi[i2] + j))));
                            _mm256_store_si256((__m256i*)(rhi + j), rh);
                        }
                    }
                } else {
                    const uint64_t *plo_i = Plo[i], *phi_i = Phi[i];
                    for (int j = 0; j < d1_vec; j += 4) {
                        __m256i rl = _mm256_xor_si256(_mm256_load_si256((const __m256i*)(rlo + j)),
                                                      _mm256_load_si256((const __m256i*)(plo_i + j)));
                        _mm256_store_si256((__m256i*)(rlo + j), rl);
                        _mm256_store_si256((__m256i*)(wlo + j), rl);
                        if (has_hi) {
                            __m256i rh = _mm256_xor_si256(_mm256_load_si256((const __m256i*)(rhi + j)),
                                                          _mm256_load_si256((const __m256i*)(phi_i + j)));
                            _mm256_store_si256((__m256i*)(rhi + j), rh);
                            _mm256_store_si256((__m256i*)(whi + j), rh);
                        }
                    }
                    goto ready_w;
                }
            }
            for (int j = 0; j < d1_vec; j += 4) {
                _mm256_store_si256((__m256i*)(wlo + j), _mm256_load_si256((const __m256i*)(rlo + j)));
                if (has_hi) _mm256_store_si256((__m256i*)(whi + j), _mm256_load_si256((const __m256i*)(rhi + j)));
            }
            ready_w:;

            int idx_skip = alo ? __builtin_ctzll(alo) : (64 + __builtin_ctzll(ahi));
            int sk = idx_skip - 1;
            if (sk < n) {
                wlo[sk] = wlo[n];
                if (has_hi) whi[sk] = whi[n];
            }

            int dep_found = 0;
#if defined(__AVX512F__)
            for(int k=0;k<n;k++){
                uint64_t h=has_hi ? whi[k] : 0;
                uint64_t l=wlo[k];
                __m512i L=_mm512_set1_epi64(l);
                if(h){
                    __m512i H=_mm512_set1_epi64(h), bit=_mm512_set1_epi64(h & -h);
                    for(int j=(k+1)&~7;j<n;j+=8){
                        __m512i hi=_mm512_load_si512(whi+j), lo=_mm512_load_si512(wlo+j);
                        __mmask8 mask=_mm512_test_epi64_mask(hi,bit);
                        _mm512_store_si512(whi+j,_mm512_mask_xor_epi64(hi,mask,hi,H));
                        _mm512_store_si512(wlo+j,_mm512_mask_xor_epi64(lo,mask,lo,L));
                    }
                }else if(l){
                    __m512i bit=_mm512_set1_epi64(l & -l);
                    for(int j=(k+1)&~7;j<n;j+=8){
                        __m512i lo=_mm512_load_si512(wlo+j);
                        _mm512_store_si512(wlo+j,_mm512_mask_xor_epi64(lo,_mm512_test_epi64_mask(lo,bit),lo,L));
                    }
                }else{
                    dep_found=1;
                    break;
                }
            }
#else
            if (has_hi) {
                for (int k = 0; k < n; k++) {
                    uint64_t xhi = whi[k];
                    uint64_t xlo = wlo[k];
                    if (xhi) {
                        int b = __builtin_ctzll(xhi);
                        __m256i bit_v = _mm256_set1_epi64x(1ULL << b);
                        __m256i phi_v = _mm256_set1_epi64x(xhi);
                        __m256i plo_v = _mm256_set1_epi64x(xlo);
                        for (int j = (k + 1) & ~3; j < n; j += 4) {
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
                        for (int j = (k + 1) & ~3; j < n; j += 4) {
                            __m256i vl = _mm256_load_si256((const __m256i*)(wlo + j));
                            __m256i msk = _mm256_cmpeq_epi64(_mm256_and_si256(vl, bit_v), bit_v);
                            _mm256_store_si256((__m256i*)(wlo + j), _mm256_xor_si256(vl, _mm256_and_si256(plo_v, msk)));
                        }
                    } else {
                        dep_found = 1;
                        break;
                    }
                }
            } else {
                for (int k = 0; k < n; k++) {
                    uint64_t xlo = wlo[k];
                    if (__builtin_expect(xlo != 0, 1)) {
                        int b = __builtin_ctzll(xlo);
                        __m256i bit_v = _mm256_set1_epi64x(1ULL << b);
                        __m256i plo_v = _mm256_set1_epi64x(xlo);
                        for (int j = (k + 1) & ~3; j < n; j += 4) {
                            __m256i vl = _mm256_load_si256((const __m256i*)(wlo + j));
                            __m256i msk = _mm256_cmpeq_epi64(_mm256_and_si256(vl, bit_v), bit_v);
                            _mm256_store_si256((__m256i*)(wlo + j), _mm256_xor_si256(vl, _mm256_and_si256(plo_v, msk)));
                        }
                    } else {
                        dep_found = 1;
                        break;
                    }
                }
            }
#endif
            if (__builtin_expect(!dep_found, 1)) continue;

            // Exact kernel extraction (only executed on rare hits!)
            uint64_t ulo = 0ULL, uhi = 0ULL;
            for (int j = 1; j < d; j++) {
                if (j == idx_skip) continue;
                uint64_t xlo = rlo[j - 1], xhi = has_hi ? rhi[j - 1] : 0ULL;
                uint64_t clo = (j < 64) ? (1ULL << j) : 0ULL;
                uint64_t chi = (j >= 64) ? (1ULL << (j - 64)) : 0ULL;
                while (xhi) {
                    int b = __builtin_ctzll(xhi);
                    uint64_t bit = 1ULL << b;
                    if (!(uhi & bit)) { piv_lo[64 + b] = xlo; piv_hi[b] = xhi; comb_lo[64 + b] = clo; comb_hi[64 + b] = chi; uhi |= bit; goto next_col2; }
                    xlo ^= piv_lo[64 + b]; xhi ^= piv_hi[b]; clo ^= comb_lo[64 + b]; chi ^= comb_hi[64 + b];
                }
                while (xlo) {
                    int b = __builtin_ctzll(xlo);
                    uint64_t bit = 1ULL << b;
                    if (!(ulo & bit)) { piv_lo[b] = xlo; comb_lo[b] = clo; comb_hi[b] = chi; ulo |= bit; goto next_col2; }
                    xlo ^= piv_lo[b]; clo ^= comb_lo[b]; chi ^= comb_hi[b];
                }
                if (eval_q(alo, ahi, clo, chi) != 0) {
                    #pragma omp critical
                    {
                        if (!found) {
                            found = 1;
                            ans_alo = alo; ans_ahi = ahi; ans_blo = clo; ans_bhi = chi;
                        }
                    }
                    break;
                }
                next_col2:;
            }
        }
    }

    if (found) {
        printf("%llx %llx %llx %llx\n",
               (unsigned long long)ans_alo, (unsigned long long)ans_ahi,
               (unsigned long long)ans_blo, (unsigned long long)ans_bhi);
    }
    return 0;
}
