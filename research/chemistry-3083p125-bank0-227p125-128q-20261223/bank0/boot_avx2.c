// Pure C99 + AVX2 + OpenMP fast bootstrap solver (4 lanes per core, multi-threaded!)
// Compatible with target_step_omp.exe / boot.c I/O format (d <= 58, m <= 64).
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <immintrin.h>
#include <omp.h>

typedef uint64_t U;
#define MAX 64
static U P[MAX][MAX], Q[MAX][MAX];

static inline U rnd(U *s) {
    U z = (*s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline U eval_bilin(U a, U b, U M[][MAX]) {
    U r = 0;
    for (; a; a &= a - 1) {
        int i = __builtin_ctzll(a);
        for (U t = b; t; t &= t - 1) r ^= M[i][__builtin_ctzll(t)];
    }
    return r;
}

static int recover(int d, int sk, U a, U *out_a, U *out_b) {
    U piv[MAX], rep[MAX], seen = 0;
    for (int j = 1; j < d; j++) if (j != sk) {
        U b = 1ULL << j;
        U r = eval_bilin(a, b, P);
        while (r) {
            U bit = r & -r;
            int k = __builtin_ctzll(r);
            if (!(seen & bit)) {
                seen |= bit; piv[k] = r; rep[k] = b;
                goto next;
            }
            r ^= piv[k]; b ^= rep[k];
        }
        if (eval_bilin(a, b, Q)) {
            if (eval_bilin(a, b, P)) return 0;
            *out_a = a; *out_b = b;
            return 1;
        }
        next:;
    }
    return 0;
}

static inline int check4(const U *base, const __m256i *patch, int n) {
    __m256i c[MAX];
    const __m256i zero = _mm256_setzero_si256();
    for (int j = 0; j < n; j++)
        c[j] = _mm256_xor_si256(_mm256_set1_epi64x((long long)base[j]), patch[j]);
    int dep = 0;
    for (int j = 0; j < n; j++) {
        __m256i y = c[j];
        __m256i b = _mm256_and_si256(y, _mm256_sub_epi64(zero, y));
        __m256i eq0 = _mm256_cmpeq_epi64(y, zero);
        dep |= _mm256_movemask_pd(_mm256_castsi256_pd(eq0));
        for (int k = j + 1; k < n; k++) {
            __m256i hit = _mm256_and_si256(c[k], b);
            __m256i mask = _mm256_cmpeq_epi64(hit, b);
            // mask is all-1 where (c[k] & b) == b; note if y==0 then b==0 so mask=all-1, XORing y=0 is a no-op!
            c[k] = _mm256_xor_si256(c[k], _mm256_and_si256(mask, y));
        }
    }
    return dep;
}

int main(void) {
    U seed, iters, hi;
    int d, m;
    if (scanf("%d%d%llu%llx", &d, &m, &iters, &seed) != 4 || d < 6 || d > 58 || m > 64) return 2;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
            if (scanf("%llx%llx", &P[i][j], &hi) != 2 || hi) return 2;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
            if (scanf("%llx", &Q[i][j]) != 1) return 2;

    int n = d - 2;
    int idx[MAX];
    for (int i = 0; i <= n; i++) idx[i] = i + 1;
    for (int i = n; i > 0; i--) {
        int k = (int)(rnd(&seed) % (U)(i + 1));
        int t = idx[i]; idx[i] = idx[k]; idx[k] = t;
    }
    int sk = idx[n];
    U a0 = (rnd(&seed) & ((1ULL << d) - 2ULL)) | (1ULL << sk);
    U hm[4] = {0, 1ULL << idx[0], 1ULL << idx[1], (1ULL << idx[0]) | (1ULL << idx[1])};
    __m256i patch[MAX];
    U delta[MAX][MAX];
    for (int j = 0; j < n; j++) {
        U b = 1ULL << idx[j];
        U v[4];
        for (int k = 0; k < 4; k++) v[k] = eval_bilin(hm[k], b, P);
        patch[j] = _mm256_loadu_si256((const __m256i *)v);
        for (int i = 0; i < n; i++) delta[i][j] = P[idx[i]][idx[j]];
    }
    U total = 1ULL << n;
    if (iters < total) total = iters;
    U n_chunks = (total + 3ULL) >> 2;
    volatile int found = 0;
    U res_a = 0, res_b = 0;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int nthr = omp_get_num_threads();
        U c_start = (n_chunks * (U)tid) / (U)nthr;
        U c_end = (n_chunks * (U)(tid + 1)) / (U)nthr;
        if (c_start < c_end) {
            U g_prev = (c_start << 2) ^ ((c_start << 2) >> 1);
            U a_loc = a0;
            for (int bit = 2; bit < n; bit++)
                if ((g_prev >> bit) & 1ULL) a_loc ^= (1ULL << idx[bit]);
            U base[MAX];
            for (int j = 0; j < n; j++) base[j] = eval_bilin(a_loc, 1ULL << idx[j], P);
            for (U c = c_start; c < c_end && !found; c++) {
                if (c > c_start) {
                    U t = c << 2;
                    int bit = __builtin_ctzll(t);
                    a_loc ^= (1ULL << idx[bit]);
                    for (int j = 0; j < n; j++) base[j] ^= delta[bit][j];
                }
                int bits = check4(base, patch, n);
                while (bits) {
                    int lane = __builtin_ctz(bits);
                    bits &= bits - 1;
                    U oa, ob;
                    if (recover(d, sk, a_loc ^ hm[lane], &oa, &ob)) {
                        #pragma omp critical
                        {
                            if (!found) { found = 1; res_a = oa; res_b = ob; }
                        }
                        break;
                    }
                }
            }
        }
    }
    if (found) { printf("%llx 0 %llx 0\n", res_a, res_b); return 0; }
    return 1;
}
