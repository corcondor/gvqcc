#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef uint64_t U;

static U Pmat[64][64];
static U Qmat[64][64];
static int D, M;

typedef struct { U key; uint32_t a, b; } Entry;

static inline U xorshift64(U *s) {
    U x = *s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    return (*s = x);
}

static inline U mix64(U x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    return x;
}

int main(void) {
    U max_trials, seed;
    if (scanf("%d%d%llu%llx", &D, &M, &max_trials, &seed) != 4) return 2;
    if (D > 30 || M > 64) return 3;
    for (int i = 0; i < D; i++) {
        for (int j = 0; j < D; j++) {
            U lo, hi;
            if (scanf("%llx%llx", &lo, &hi) != 2) return 2;
            Pmat[i][j] = lo;
        }
    }
    for (int i = 0; i < D; i++) {
        for (int j = 0; j < D; j++) {
            if (scanf("%llx", &Qmat[i][j]) != 1) return 2;
        }
    }

    // Detect if U[0] is constant 1 (Pmat[0][j] == 0 for all j) -> skip bit 0 so every plane is visited ONCE!
    int skip0 = 1;
    for (int j = 0; j < D; j++) if (Pmat[0][j] != 0 || Qmat[0][j] != 0) { skip0 = 0; break; }
    int Deff = D - skip0;

    int bits = (M >= 46) ? 24 : (M >= 44 ? 24 : (M >= 42 ? 23 : 22));
    size_t sz = (size_t)1 << bits;
    size_t mask = sz - 1;
    Entry *tab = (Entry *)calloc(sz, sizeof(Entry));
    if (!tab) return 4;

    size_t max_ins = (size_t)(sz * 0.50);
    if ((U)max_ins > max_trials) max_ins = (size_t)max_trials;

    U rng = seed ? seed : 0x123456789abcdefULL;
    uint32_t dmask = (1u << Deff) - 1u;
    size_t inserted = 0;
    uint32_t hit_a = 0, hit_b = 0, hit_c = 0, hit_d = 0;
    int found = 0;

    uint32_t max_a = (Deff <= 15) ? dmask : 65535u;
    uint32_t step_b = (Deff <= 14) ? dmask : 4096u;
    uint32_t stride_a = ((uint32_t)xorshift64(&rng) | 1u);
    uint32_t cur_a = (uint32_t)(xorshift64(&rng) & dmask);

    for (uint32_t ai = 0; ai < max_a && inserted < max_ins && !found; ai++) {
        uint32_t ae;
        if (Deff <= 15) {
            cur_a = (cur_a + stride_a) & dmask;
            if (!cur_a) continue;
            ae = cur_a;
        } else {
            ae = (uint32_t)(xorshift64(&rng) & dmask);
            if (!ae) continue;
        }
        uint32_t a = ae << skip0;
        U Pa[32], Qa[32];
        for (int j = 0; j < Deff; j++) { Pa[j] = 0; Qa[j] = 0; }
        uint32_t tmp = a;
        while (tmp) {
            int i = __builtin_ctz(tmp);
            tmp &= tmp - 1;
            for (int j = 0; j < Deff; j++) {
                Pa[j] ^= Pmat[i][j + skip0];
                Qa[j] ^= Qmat[i][j + skip0];
            }
        }
        uint32_t base_be = (Deff <= 14) ? 0u : ((uint32_t)(xorshift64(&rng) & dmask));
        U pval = 0, qval = 0;
        if (base_be) {
            uint32_t tb = base_be;
            while (tb) {
                int j = __builtin_ctz(tb); tb &= tb - 1;
                pval ^= Pa[j]; qval ^= Qa[j];
            }
        }
        uint32_t be = base_be;
        for (uint32_t bi = 1; bi <= step_b && inserted < max_ins; bi++) {
            int flip = __builtin_ctz(bi);
            if (flip >= Deff) break;
            be ^= (1u << flip);
            pval ^= Pa[flip];
            qval ^= Qa[flip];
            if (!be || !qval || !pval) continue;
            // Canonical 2-plane representative: ae < be < (ae ^ be) visits every distinct 2-plane ONCE!
            if (Deff <= 14 && !(ae < be && be < (ae ^ be))) continue;
            uint32_t b = be << skip0;
            size_t h = (size_t)(mix64(pval) & mask);
            while (1) {
                U k = tab[h].key;
                if (k == 0) {
                    tab[h].key = pval;
                    tab[h].a = a;
                    tab[h].b = b;
                    inserted++;
                    break;
                }
                if (k == pval) {
                    uint32_t c = tab[h].a, d = tab[h].b;
                    U qc = 0;
                    uint32_t tc = c;
                    while (tc) {
                        int i = __builtin_ctz(tc); tc &= tc - 1;
                        uint32_t td = d;
                        while (td) {
                            int j = __builtin_ctz(td); td &= td - 1;
                            qc ^= Qmat[i][j];
                        }
                    }
                    if (qc != qval) {
                        hit_a = a; hit_b = b; hit_c = c; hit_d = d;
                        found = 1;
                        break;
                    }
                    break;
                }
                h = (h + 1) & mask;
            }
            if (found) break;
        }
    }
    free(tab);
    if (!found) return 1;
    printf("%x %x %x %x\n", hit_a, hit_b, hit_c, hit_d);
    return 0;
}
