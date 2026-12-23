#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline uint32_t xor_tms(uint64_t lo, uint64_t hi, const uint32_t *tms) {
    uint32_t acc = 0;
    while (lo) {
        int b = __builtin_ctzll(lo);
        acc ^= tms[b];
        lo &= lo - 1;
    }
    while (hi) {
        int b = __builtin_ctzll(hi);
        acc ^= tms[64 + b];
        hi &= hi - 1;
    }
    return acc;
}

int main(void) {
    int nU, nK;
    uint64_t max_trials, seed;
    if (scanf("%d %d %llu %llx", &nU, &nK, &max_trials, &seed) != 4) return 1;
    uint32_t tgt0, cH0;
    uint64_t hu0_lo, hu0_hi, hv0_lo, hv0_hi;
    if (scanf("%x %llx %llx %llx %llx %x", &tgt0, &hu0_lo, &hu0_hi, &hv0_lo, &hv0_hi, &cH0) != 6) return 1;
    uint32_t tms[94];
    for (int i = 0; i < 94; i++) {
        if (scanf("%x", &tms[i]) != 1) return 1;
    }
    uint64_t U_hu_lo[64], U_hu_hi[64], U_hv_lo[64], U_hv_hi[64];
    uint32_t U_cH[64];
    for (int i = 0; i < nU; i++) {
        if (scanf("%llx %llx %llx %llx %x", &U_hu_lo[i], &U_hu_hi[i], &U_hv_lo[i], &U_hv_hi[i], &U_cH[i]) != 5) return 1;
    }
    uint64_t K_hv_lo[64], K_hv_hi[64];
    uint32_t K_cH[64];
    for (int i = 0; i < nK; i++) {
        if (scanf("%llx %llx %x", &K_hv_lo[i], &K_hv_hi[i], &K_cH[i]) != 3) return 1;
    }

    int found = 0;
    uint64_t ans_m = 0, ans_cm = 0;
    uint64_t u_mask = (nU >= 64) ? ~0ULL : ((1ULL << nU) - 1ULL);
    int exhaustive = (nU <= 25 && (1ULL << nU) <= max_trials);
    uint64_t total = exhaustive ? (1ULL << nU) : max_trials;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int nthr = omp_get_num_threads();
        uint64_t rng = seed ^ (0x9e3779b97f4a7c15ULL * (uint64_t)(tid + 1));
        uint64_t chunk = (total + nthr - 1) / nthr;
        uint64_t start = (uint64_t)tid * chunk;
        uint64_t end = start + chunk;
        if (end > total) end = total;

        uint32_t piv[30];
        uint64_t pmask[30];

        for (uint64_t it = start; it < end; it++) {
            if ((it & 255) == 0 && __atomic_load_n(&found, __ATOMIC_RELAXED)) break;
            uint64_t m = exhaustive ? it : (it == 0 ? 0ULL : (splitmix64(&rng) & u_mask));
            uint64_t hu_lo = hu0_lo, hu_hi = hu0_hi, hv_lo = hv0_lo, hv_hi = hv0_hi;
            uint32_t cH = cH0;
            uint64_t mm = m;
            while (mm) {
                int bi = __builtin_ctzll(mm);
                hu_lo ^= U_hu_lo[bi]; hu_hi ^= U_hu_hi[bi];
                hv_lo ^= U_hv_lo[bi]; hv_hi ^= U_hv_hi[bi];
                cH ^= U_cH[bi];
                mm &= mm - 1;
            }
            uint32_t rhs = tgt0 ^ cH ^ xor_tms(hu_lo & hv_lo, hu_hi & hv_hi, tms);

            memset(piv, 0, sizeof(piv));
            for (int ei = 0; ei < nK; ei++) {
                uint32_t col = K_cH[ei] ^ xor_tms(hu_lo & K_hv_lo[ei], hu_hi & K_hv_hi[ei], tms);
                uint64_t cm = 1ULL << ei;
                while (col) {
                    int b = 31 - __builtin_clz(col);
                    if (piv[b]) { col ^= piv[b]; cm ^= pmask[b]; }
                    else { piv[b] = col; pmask[b] = cm; break; }
                }
            }
            uint32_t rem = rhs;
            uint64_t cm = 0;
            while (rem) {
                int b = 31 - __builtin_clz(rem);
                if (piv[b]) { rem ^= piv[b]; cm ^= pmask[b]; }
                else break;
            }
            if (rem == 0) {
                #pragma omp critical
                {
                    if (!found) {
                        __atomic_store_n(&found,1,__ATOMIC_RELAXED);
                        ans_m = m;
                        ans_cm = cm;
                    }
                }
                break;
            }
        }
    }
    if (found) {
        printf("%llx %llx\n", (unsigned long long)ans_m, (unsigned long long)ans_cm);
        return 0;
    }
    return 2;
}
