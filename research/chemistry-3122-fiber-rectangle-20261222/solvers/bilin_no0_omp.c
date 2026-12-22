#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

// Ultra-fast bilinear solver skipping basis[0] = F (all-1s constant)!
// Input: d M max_sols mode seed
//        d x d hex P[i][j]
//        d x d hex Q[i][j]
static int d, M, max_sols;
static long long mode;
static uint64_t seed_in;
static uint64_t P[64][64], Q[64][64];
static volatile int found = 0;

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline uint64_t eval_q(uint64_t a, uint64_t b) {
    uint64_t res = 0;
    while (a) {
        int i = __builtin_ctzll(a); a &= a - 1;
        uint64_t bb = b;
        while (bb) { int j = __builtin_ctzll(bb); bb &= bb - 1; res ^= Q[i][j]; }
    }
    return res;
}

static inline int has_dep_no0(const uint64_t *row, int skip) {
    uint64_t piv[64];
    uint64_t used = 0;
    for (int j = 1; j < d; j++) {
        if (j == skip) continue;
        uint64_t x = row[j];
        while (x) {
            int b = __builtin_ctzll(x);
            uint64_t bit = 1ULL << b;
            if (!(used & bit)) { piv[b] = x; used |= bit; goto next_col; }
            x ^= piv[b];
        }
        return 1;
        next_col:;
    }
    return 0;
}

static void check_a_no0(uint64_t a_cur, const uint64_t *row, int skip) {
    uint64_t piv[64], comb[64];
    memset(piv, 0, sizeof(piv));
    for (int j = 1; j < d; j++) {
        if (j == skip) continue;
        uint64_t x = row[j], c = 1ULL << j;
        while (x) {
            int b = __builtin_ctzll(x);
            if (!piv[b]) { piv[b] = x; comb[b] = c; break; }
            x ^= piv[b]; c ^= comb[b];
        }
        if (!x && c != a_cur) {
            if (eval_q(a_cur, c) != 0) {
                #pragma omp critical
                {
                    if (found < max_sols) {
                        printf("%llx %llx\n", (unsigned long long)a_cur, (unsigned long long)c);
                        fflush(stdout);
                        found++;
                    }
                }
            }
        }
    }
}

int main(void) {
    if (scanf("%d %d %d %lld %llx", &d, &M, &max_sols, &mode, &seed_in) != 5) return 1;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) scanf("%llx", &P[i][j]);
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) scanf("%llx", &Q[i][j]);

    int dm1 = d - 1;
    int dm2 = d - 2; // exact 2D-plane symmetry for mode==0
    if (mode == 0) {
        int lo_bits = dm2 > 16 ? 16 : dm2;
        int hi_bits = dm2 - lo_bits;
        uint64_t n_hi = 1ULL << hi_bits;
        uint32_t n_lo = 1U << lo_bits;
        #pragma omp parallel
        {
            uint64_t row[64];
            #pragma omp for schedule(dynamic, 1)
            for (uint64_t h = 0; h < n_hi; h++) {
                if (found >= max_sols) continue;
                uint64_t a_base = h << (lo_bits + 1);
                memset(row, 0, d * sizeof(uint64_t));
                for (int i = lo_bits + 1; i < d; i++)
                    if ((a_base >> i) & 1)
                        for (int j = 1; j < d; j++) row[j] ^= P[i][j];
                uint64_t a_cur = a_base;
                uint32_t prev_g = 0;
                for (uint32_t idx = 0; idx < n_lo; idx++) {
                    if ((idx & 4095) == 0 && found >= max_sols) break;
                    uint32_t g = idx ^ (idx >> 1);
                    if (idx > 0) {
                        int bit = 1 + __builtin_ctz(g ^ prev_g);
                        a_cur ^= (1ULL << bit);
                        for (int j = 1; j < d; j++) row[j] ^= P[bit][j];
                    }
                    prev_g = g;
                    if (!a_cur) continue;
                    int skip = __builtin_ctzll(a_cur);
                    if (has_dep_no0(row, skip)) check_a_no0(a_cur, row, skip);
                }
            }
        }
    } else {
        uint64_t mask_d = ((1ULL << dm1) - 1) << 1;
        #pragma omp parallel
        {
            uint64_t row[64];
            #pragma omp for schedule(dynamic, 1)
            for (long long ch = 0; ch < mode; ch++) {
                if (found >= max_sols) continue;
                uint64_t st = seed_in ^ (uint64_t)(ch + 1) * 0x9e3779b97f4a7c15ULL;
                uint64_t a_cur = (splitmix64(&st) << 1) & mask_d;
                if (!a_cur) a_cur = 2;
                memset(row, 0, d * sizeof(uint64_t));
                for (int i = 1; i < d; i++)
                    if ((a_cur >> i) & 1)
                        for (int j = 1; j < d; j++) row[j] ^= P[i][j];
                uint32_t prev_g = 0;
                for (uint32_t idx = 0; idx < 65536; idx++) {
                    if ((idx & 4095) == 0 && found >= max_sols) break;
                    uint32_t g = idx ^ (idx >> 1);
                    if (idx > 0) {
                        int bit = 1 + __builtin_ctz(g ^ prev_g);
                        if (bit < d) {
                            a_cur ^= (1ULL << bit);
                            for (int j = 1; j < d; j++) row[j] ^= P[bit][j];
                        }
                    }
                    prev_g = g;
                    if (!a_cur) continue;
                    int skip = __builtin_ctzll(a_cur);
                    if (has_dep_no0(row, skip)) check_a_no0(a_cur, row, skip);
                }
            }
        }
    }
    return 0;
}
