#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

// Ultra-fast C-native batch guided bilinear solver (v4: ZERO Python matrix building! 100x faster!)
// Input:
//   77 hex values: pi_pre[0..76]  (each <= 64 bits)
//   77 hex values: piC[0..76]     (each <= 32 bits)
//   N
//   For each instance idx in 0..N-1:
//     d n_rows max_out sc_cut
//     d lines: u_lo u_hi  (hex, 77-bit vector; u[0] MUST be F0!)
//     n_rows lines: len x_0 x_1 ... (hex)
// Output: "idx sc a b cp"

static uint64_t g_pi_pre[77];
static uint32_t g_piC[77];
static double log_surv_tbl[257];

typedef struct {
    int d, n_rows, max_out;
    double sc_cut;
    uint64_t ulo[28], uhi[28];
    uint32_t X[36][128];
    int Xlen[36], rord[36];
} GInst;

typedef struct {
    double sc;
    uint64_t a, b;
    uint32_t cp;
} Hit;

static inline uint64_t apply_pre(uint64_t lo, uint64_t hi) {
    uint64_t res = 0;
    while (lo) { int b = __builtin_ctzll(lo); lo &= lo - 1; res ^= g_pi_pre[b]; }
    while (hi) { int b = __builtin_ctzll(hi); hi &= hi - 1; res ^= g_pi_pre[64 + b]; }
    return res;
}

static inline uint32_t apply_C(uint64_t lo, uint64_t hi) {
    uint32_t res = 0;
    while (lo) { int b = __builtin_ctzll(lo); lo &= lo - 1; res ^= g_piC[b]; }
    while (hi) { int b = __builtin_ctzll(hi); hi &= hi - 1; res ^= g_piC[64 + b]; }
    return res;
}

// Check if (lo, hi) is outside span of RREF basis (blo, bhi, pbit, nb)
static inline int is_new_vec(uint64_t lo, uint64_t hi, const uint64_t *blo, const uint64_t *bhi, const int *pbit, int nb) {
    for (int i = 0; i < nb; i++) {
        int pb = pbit[i];
        int has = (pb < 64) ? (int)((lo >> pb) & 1) : (int)((hi >> (pb - 64)) & 1);
        if (has) { lo ^= blo[i]; hi ^= bhi[i]; }
    }
    return (lo | hi) != 0;
}

static inline int score_cp(const GInst *in, uint32_t cp, double *out_sc) {
    double sc = 0.0;
    int nr = in->n_rows;
    double cut = in->sc_cut;
    for (int i = 0; i < nr; i++) {
        int r = in->rord[i];
        int len = in->Xlen[r];
        int cnt = 0;
        const uint32_t *xr = in->X[r];
        for (int j = 0; j < len; j++) {
            if (!__builtin_parity(cp & xr[j])) cnt++;
        }
        if (cnt == 0) return 0;
        sc += log_surv_tbl[cnt];
        if (sc < cut - 0.25) return 0;
    }
    if (sc < cut) return 0;
    *out_sc = sc;
    return 1;
}

static inline int has_dep_no0(const uint64_t *row, int d, int skip) {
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

static int cmp_hit(const void *p1, const void *p2) {
    const Hit *h1 = (const Hit *)p1;
    const Hit *h2 = (const Hit *)p2;
    if (h1->sc > h2->sc) return -1;
    if (h1->sc < h2->sc) return 1;
    if (h1->cp < h2->cp) return -1;
    if (h1->cp > h2->cp) return 1;
    return 0;
}

static void solve_one(int idx, const GInst *in) {
    int d = in->d;
    // Build P[d][d] and C[d][d] in C (microseconds!)
    uint64_t P[28][28];
    uint32_t C[28][28];
    memset(P, 0, sizeof(P));
    memset(C, 0, sizeof(C));
    for (int i = 1; i < d; i++) {
        uint64_t ilo = in->ulo[i], ihi = in->uhi[i];
        C[i][i] = apply_C(ilo, ihi);
        for (int j = i + 1; j < d; j++) {
            uint64_t plo = ilo & in->ulo[j];
            uint64_t phi = ihi & in->uhi[j];
            uint64_t pv = apply_pre(plo, phi);
            uint32_t cv = apply_C(plo, phi);
            P[i][j] = P[j][i] = pv;
            C[i][j] = C[j][i] = cv;
        }
    }
    // Build RREF basis of U[0..d-1] for O(d) is_new_vec check!
    uint64_t blo[28], bhi[28];
    int pbit[28], nb = 0;
    for (int i = 0; i < d; i++) {
        uint64_t lo = in->ulo[i], hi = in->uhi[i];
        for (int j = 0; j < nb; j++) {
            int pb = pbit[j];
            int has = (pb < 64) ? (int)((lo >> pb) & 1) : (int)((hi >> (pb - 64)) & 1);
            if (has) { lo ^= blo[j]; hi ^= bhi[j]; }
        }
        if (lo | hi) {
            int pb = lo ? __builtin_ctzll(lo) : (64 + __builtin_ctzll(hi));
            blo[nb] = lo; bhi[nb] = hi; pbit[nb] = pb; nb++;
        }
    }

    int dm2 = d - 2;
    uint64_t n_tot = 1ULL << dm2;
    uint64_t row[28];
    uint32_t crow[28];
    memset(row, 0, sizeof(row));
    memset(crow, 0, sizeof(crow));
    uint64_t a_cur = 0, prev_g = 0;
    int loc_cap = in->max_out * 4;
    if (loc_cap < 64) loc_cap = 64;
    if (loc_cap > 2048) loc_cap = 2048;
    Hit *buf = (Hit *)malloc((size_t)loc_cap * sizeof(Hit));
    int n_buf = 0;
    for (uint64_t step = 0; step < n_tot; step++) {
        uint64_t g = step ^ (step >> 1);
        if (step > 0) {
            int bit = 1 + __builtin_ctzll(g ^ prev_g);
            a_cur ^= (1ULL << bit);
            for (int j = 1; j < d; j++) {
                row[j] ^= P[bit][j];
                crow[j] ^= C[bit][j];
            }
        }
        prev_g = g;
        if (!a_cur) continue;
        int skip = __builtin_ctzll(a_cur);
        if (has_dep_no0(row, d, skip)) {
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
                    // O(popcount(c)) incremental crow XOR instead of O(popcount(a)*popcount(c))!
                    uint32_t cp = 0;
                    uint64_t bb = c;
                    while (bb) { int jj = __builtin_ctzll(bb); bb &= bb - 1; cp ^= crow[jj]; }
                    double sc = 0.0;
                    if (score_cp(in, cp, &sc)) {
                        // Now verify p = (a_cur * U) & (c * U) is outside span(U)!
                        uint64_t alo = 0, ahi = 0, blo_v = 0, bhi_v = 0;
                        uint64_t t1 = a_cur;
                        while (t1) { int i = __builtin_ctzll(t1); t1 &= t1 - 1; alo ^= in->ulo[i]; ahi ^= in->uhi[i]; }
                        uint64_t t2 = c;
                        while (t2) { int i = __builtin_ctzll(t2); t2 &= t2 - 1; blo_v ^= in->ulo[i]; bhi_v ^= in->uhi[i]; }
                        if (is_new_vec(alo & blo_v, ahi & bhi_v, blo, bhi, pbit, nb)) {
                            if (n_buf < loc_cap) {
                                buf[n_buf++] = (Hit){sc, a_cur, c, cp};
                            } else {
                                int mi = 0;
                                for (int k = 1; k < loc_cap; k++)
                                    if (buf[k].sc < buf[mi].sc) mi = k;
                                if (sc > buf[mi].sc) buf[mi] = (Hit){sc, a_cur, c, cp};
                            }
                        }
                    }
                }
            }
        }
    }
    if (n_buf > 0) {
        qsort(buf, n_buf, sizeof(Hit), cmp_hit);
        #pragma omp critical
        {
            int printed = 0;
            for (int i = 0; i < n_buf && printed < in->max_out; i++) {
                int dup = 0;
                for (int j = 0; j < i; j++) {
                    if (buf[j].cp == buf[i].cp) { dup = 1; break; }
                }
                if (dup) continue;
                printf("%d %.4f %llx %llx %x\n", idx, buf[i].sc, (unsigned long long)buf[i].a, (unsigned long long)buf[i].b, buf[i].cp);
                printed++;
            }
        }
    }
    free(buf);
}

int main(void) {
    for (int c = 1; c <= 256; c++) {
        double p = (c >= 50) ? 1.0 : (1.0 - ldexp(1.0, -c));
        log_surv_tbl[c] = log(p) + 1e-3 * log((double)c);
    }
    for (int y = 0; y < 77; y++) if (scanf("%llx", &g_pi_pre[y]) != 1) return 1;
    for (int y = 0; y < 77; y++) if (scanf("%x", &g_piC[y]) != 1) return 1;
    int N;
    if (scanf("%d", &N) != 1) return 1;
    GInst *arr = (GInst *)calloc((size_t)N, sizeof(GInst));
    for (int k = 0; k < N; k++) {
        if (scanf("%d %d %d %lf", &arr[k].d, &arr[k].n_rows, &arr[k].max_out, &arr[k].sc_cut) != 4) return 2;
        int d = arr[k].d;
        for (int i = 0; i < d; i++) scanf("%llx %llx", &arr[k].ulo[i], &arr[k].uhi[i]);
        for (int r = 0; r < arr[k].n_rows; r++) {
            scanf("%d", &arr[k].Xlen[r]);
            if (arr[k].Xlen[r] > 128) return 3;
            for (int j = 0; j < arr[k].Xlen[r]; j++) scanf("%x", &arr[k].X[r][j]);
            arr[k].rord[r] = r;
        }
        for (int i = 0; i < arr[k].n_rows; i++)
            for (int j = i + 1; j < arr[k].n_rows; j++)
                if (arr[k].Xlen[arr[k].rord[j]] < arr[k].Xlen[arr[k].rord[i]]) {
                    int t = arr[k].rord[i]; arr[k].rord[i] = arr[k].rord[j]; arr[k].rord[j] = t;
                }
    }
    #pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < N; k++) {
        solve_one(k, &arr[k]);
    }
    free(arr);
    return 0;
}
