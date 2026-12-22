#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

// Ultra-fast guided bilinear product finder (v2: skips U[0]=1 gauge symmetry, keeps TOP max_out by score, dedups cp!)
// Convention: basis vector 0 MUST be F (all-1s constant), so P[i][0] == P[0][j] == 0.
// Searches a in [1 .. 2^(d-1)-1] shifted left by 1 (i.e. bit 0 == 0), and b with bit 0 == 0.
// Input:
//   d M n_rows max_out mode seed
//   d x d hex P[i][j]  (M <= 64)
//   d x d hex Q[i][j]
//   d x d hex C[i][j]  (<= 32 bits)
//   n_rows lines: len x_0 x_1 ... (hex)

static int d, M, n_rows, max_out;
static long long mode;
static uint64_t seed_in;
static uint64_t P[40][40], Q[40][40];
static uint32_t C[40][40];
static uint32_t X[64][256];
static int Xlen[64], rord[64];

typedef struct {
    double sc;
    uint64_t a, b;
    uint32_t cp;
} Hit;

static Hit *hits = NULL;
static int n_hits = 0;
static int cap_hits = 0;
static long long total_valid = 0;
static long long total_surv = 0;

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

static inline uint32_t eval_c(uint64_t a, uint64_t b) {
    uint32_t res = 0;
    while (a) {
        int i = __builtin_ctzll(a); a &= a - 1;
        uint64_t bb = b;
        while (bb) { int j = __builtin_ctzll(bb); bb &= bb - 1; res ^= C[i][j]; }
    }
    return res;
}

static double log_surv_tbl[257];

static inline int score_cp(uint32_t cp, double *out_sc) {
    double sc = 0.0;
    for (int i = 0; i < n_rows; i++) {
        int r = rord[i];
        int len = Xlen[r];
        int cnt = 0;
        for (int j = 0; j < len; j++) {
            if (!__builtin_parity(cp & X[r][j])) cnt++;
        }
        if (cnt == 0) return 0;
        sc += log_surv_tbl[cnt];
    }
    *out_sc = sc;
    return 1;
}

static int cmp_hit(const void *p1, const void *p2) {
    const Hit *h1 = (const Hit *)p1;
    const Hit *h2 = (const Hit *)p2;
    if (h1->sc > h2->sc) return -1;
    if (h1->sc < h2->sc) return 1;
    if (h1->cp < h2->cp) return -1;
    if (h1->cp > h2->cp) return 1;
    return 0;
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

static void check_a_no0(uint64_t a_cur, const uint64_t *row, int skip,
                        long long *loc_valid, long long *loc_surv,
                        Hit *loc_buf, int *loc_n, int loc_cap) {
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
            // Canonicalize pair to avoid 2x duplicate (a, c) vs (c, a) when exhaustive
            if (eval_q(a_cur, c) != 0) {
                (*loc_valid)++;
                uint32_t cp = eval_c(a_cur, c);
                double sc = 0.0;
                if (score_cp(cp, &sc)) {
                    (*loc_surv)++;
                    if (*loc_n < loc_cap) {
                        loc_buf[(*loc_n)++] = (Hit){sc, a_cur, c, cp};
                    } else {
                        // Replace min if better
                        int mi = 0;
                        for (int k = 1; k < loc_cap; k++)
                            if (loc_buf[k].sc < loc_buf[mi].sc) mi = k;
                        if (sc > loc_buf[mi].sc) loc_buf[mi] = (Hit){sc, a_cur, c, cp};
                    }
                }
            }
        }
    }
}

int main(void) {
    for (int c = 1; c <= 256; c++) {
        double p = (c >= 50) ? 1.0 : (1.0 - ldexp(1.0, -c));
        log_surv_tbl[c] = log(p) + 1e-3 * log((double)c);
    }
    if (scanf("%d %d %d %d %lld %llx", &d, &M, &n_rows, &max_out, &mode, &seed_in) != 6) return 1;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) scanf("%llx", &P[i][j]);
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) scanf("%llx", &Q[i][j]);
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) scanf("%x", &C[i][j]);
    for (int r = 0; r < n_rows; r++) {
        scanf("%d", &Xlen[r]);
        if (Xlen[r] > 256) return 2;
        for (int j = 0; j < Xlen[r]; j++) scanf("%x", &X[r][j]);
        rord[r] = r;
    }
    for (int i = 0; i < n_rows; i++)
        for (int j = i + 1; j < n_rows; j++)
            if (Xlen[rord[j]] < Xlen[rord[i]]) { int t = rord[i]; rord[i] = rord[j]; rord[j] = t; }

    int loc_cap = max_out * 4;
    if (loc_cap < 256) loc_cap = 256;
    if (loc_cap > 16384) loc_cap = 16384;
    cap_hits = loc_cap * 32;
    hits = (Hit *)malloc((size_t)cap_hits * sizeof(Hit));

    int dm1 = d - 1; // bits 1..d-1
    int dm2 = d - 2; // exact 2D-plane symmetry for mode==0: bit (d-1) == 0
    if (mode == 0) {
        int lo_bits = dm2 > 16 ? 16 : dm2;
        int hi_bits = dm2 - lo_bits;
        uint64_t n_hi = 1ULL << hi_bits;
        uint32_t n_lo = 1U << lo_bits;
        #pragma omp parallel
        {
            uint64_t row[40];
            long long loc_valid = 0, loc_surv = 0;
            Hit *loc_buf = (Hit *)malloc((size_t)loc_cap * sizeof(Hit));
            int loc_n = 0;
            #pragma omp for schedule(dynamic, 1)
            for (uint64_t h = 0; h < n_hi; h++) {
                uint64_t a_base = (h << (lo_bits + 1));
                memset(row, 0, d * sizeof(uint64_t));
                for (int i = lo_bits + 1; i < d; i++)
                    if ((a_base >> i) & 1)
                        for (int j = 1; j < d; j++) row[j] ^= P[i][j];
                uint64_t a_cur = a_base;
                uint32_t prev_g = 0;
                for (uint32_t idx = 0; idx < n_lo; idx++) {
                    uint32_t g = idx ^ (idx >> 1);
                    if (idx > 0) {
                        int bit = 1 + __builtin_ctz(g ^ prev_g);
                        a_cur ^= (1ULL << bit);
                        for (int j = 1; j < d; j++) row[j] ^= P[bit][j];
                    }
                    prev_g = g;
                    if (!a_cur) continue;
                    int skip = __builtin_ctzll(a_cur);
                    if (has_dep_no0(row, skip))
                        check_a_no0(a_cur, row, skip, &loc_valid, &loc_surv, loc_buf, &loc_n, loc_cap);
                }
            }
            #pragma omp critical
            {
                total_valid += loc_valid;
                total_surv += loc_surv;
                for (int k = 0; k < loc_n && n_hits < cap_hits; k++) hits[n_hits++] = loc_buf[k];
            }
            free(loc_buf);
        }
    } else {
        uint64_t mask_d = ((1ULL << dm1) - 1) << 1;
        #pragma omp parallel
        {
            uint64_t row[40];
            long long loc_valid = 0, loc_surv = 0;
            Hit *loc_buf = (Hit *)malloc((size_t)loc_cap * sizeof(Hit));
            int loc_n = 0;
            #pragma omp for schedule(dynamic, 1)
            for (long long ch = 0; ch < mode; ch++) {
                uint64_t st = seed_in ^ (uint64_t)(ch + 1) * 0x9e3779b97f4a7c15ULL;
                uint64_t a_cur = (splitmix64(&st) << 1) & mask_d;
                if (!a_cur) a_cur = 2;
                memset(row, 0, d * sizeof(uint64_t));
                for (int i = 1; i < d; i++)
                    if ((a_cur >> i) & 1)
                        for (int j = 1; j < d; j++) row[j] ^= P[i][j];
                uint32_t prev_g = 0;
                for (uint32_t idx = 0; idx < 65536; idx++) {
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
                    if (has_dep_no0(row, skip))
                        check_a_no0(a_cur, row, skip, &loc_valid, &loc_surv, loc_buf, &loc_n, loc_cap);
                }
            }
            #pragma omp critical
            {
                total_valid += loc_valid;
                total_surv += loc_surv;
                for (int k = 0; k < loc_n && n_hits < cap_hits; k++) hits[n_hits++] = loc_buf[k];
            }
            free(loc_buf);
        }
    }

    qsort(hits, n_hits, sizeof(Hit), cmp_hit);
    // Deduplicate by cp (keep highest score for each distinct cp)
    int printed = 0;
    for (int i = 0; i < n_hits && printed < max_out; i++) {
        int dup = 0;
        for (int j = 0; j < i; j++) {
            if (hits[j].cp == hits[i].cp) { dup = 1; break; }
        }
        if (dup) continue;
        printf("%.4f %llx %llx %x\n", hits[i].sc, (unsigned long long)hits[i].a, (unsigned long long)hits[i].b, hits[i].cp);
        printed++;
    }
    fprintf(stderr, "STATS valid=%lld surv=%lld out=%d\n", total_valid, total_surv, printed);
    free(hits);
    return 0;
}
