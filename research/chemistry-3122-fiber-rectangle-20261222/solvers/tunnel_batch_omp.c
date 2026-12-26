#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

// Ultra-fast C-native batch bilinear T7-tunnel scanner (ZERO Python matrix building!)
// Input:
//   nT (number of target vectors T_vecs, e.g. 7 for Q6 + [sv])
//   nT lines: t_lo t_hi (hex, 77-bit target vectors)
//   N (number of U instances)
//   For each instance idx in 0..N-1:
//     d max_sols
//     d lines: u_lo u_hi (hex, 77-bit vectors; u[0] MUST be F0!)
// Output: "idx a b" (hex)

typedef struct {
    int d, max_sols;
    uint64_t ulo[32], uhi[32];
} TInst;

static int g_nT;
static uint64_t g_tlo[16], g_thi[16];

static inline int is_new_vec(uint64_t lo, uint64_t hi, const uint64_t *blo, const uint64_t *bhi, const int *pbit, int nb) {
    for (int i = 0; i < nb; i++) {
        int pb = pbit[i];
        int has = (pb < 64) ? (int)((lo >> pb) & 1) : (int)((hi >> (pb - 64)) & 1);
        if (has) { lo ^= blo[i]; hi ^= bhi[i]; }
    }
    return (lo | hi) != 0;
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

static void solve_inst(int idx, const TInst *in) {
    int d = in->d;
    // Build RREF of U (for is_new_vec) AND RREF of U + T (for projection piP onto F_2^{77} / span(U + T))!
    uint64_t ublo[32], ubhi[32];
    int upbit[32], unb = 0;
    uint64_t tblo[48], tbhi[48];
    int tpbit[48], tnb = 0;
    for (int i = 0; i < d; i++) {
        uint64_t lo = in->ulo[i], hi = in->uhi[i];
        for (int j = 0; j < unb; j++) {
            int pb = upbit[j];
            if ((pb < 64) ? ((lo >> pb) & 1) : ((hi >> (pb - 64)) & 1)) { lo ^= ublo[j]; hi ^= ubhi[j]; }
        }
        if (lo | hi) {
            int pb = lo ? __builtin_ctzll(lo) : (64 + __builtin_ctzll(hi));
            ublo[unb] = lo; ubhi[unb] = hi; upbit[unb] = pb; unb++;
            tblo[tnb] = lo; tbhi[tnb] = hi; tpbit[tnb] = pb; tnb++;
        }
    }
    for (int i = 0; i < g_nT; i++) {
        uint64_t lo = g_tlo[i], hi = g_thi[i];
        for (int j = 0; j < tnb; j++) {
            int pb = tpbit[j];
            if ((pb < 64) ? ((lo >> pb) & 1) : ((hi >> (pb - 64)) & 1)) { lo ^= tblo[j]; hi ^= tbhi[j]; }
        }
        if (lo | hi) {
            int pb = lo ? __builtin_ctzll(lo) : (64 + __builtin_ctzll(hi));
            tblo[tnb] = lo; tbhi[tnb] = hi; tpbit[tnb] = pb; tnb++;
        }
    }
    // Back-substitute tblo/tbhi to full RREF so non-pivot coordinates directly give quotient projection!
    for (int i = tnb - 1; i >= 0; i--) {
        int pb = tpbit[i];
        for (int j = 0; j < i; j++) {
            if ((pb < 64) ? ((tblo[j] >> pb) & 1) : ((tbhi[j] >> (pb - 64)) & 1)) {
                tblo[j] ^= tblo[i]; tbhi[j] ^= tbhi[i];
            }
        }
    }
    // Map the 77 - tnb (<= 64) non-pivot bit positions to 0..M-1!
    int is_piv[77];
    memset(is_piv, 0, sizeof(is_piv));
    for (int i = 0; i < tnb; i++) is_piv[tpbit[i]] = 1;
    int nonpiv_idx[77];
    int M = 0;
    for (int y = 0; y < 77; y++) {
        if (!is_piv[y]) nonpiv_idx[y] = M++;
        else nonpiv_idx[y] = -1;
    }
    // Compute piP[y] (M-bit quotient coordinate of e_y mod span(U + T))!
    // For non-pivot y: e_y -> 1 << nonpiv_idx[y].
    // For pivot y = tpbit[i]: e_y == sum_{z non-pivot in row i} e_z mod span(U + T)!
    uint64_t piP[77];
    memset(piP, 0, sizeof(piP));
    for (int y = 0; y < 77; y++) {
        if (!is_piv[y]) piP[y] = 1ULL << nonpiv_idx[y];
    }
    for (int i = 0; i < tnb; i++) {
        uint64_t lo = tblo[i], hi = tbhi[i];
        uint64_t mask = 0;
        while (lo) { int b = __builtin_ctzll(lo); lo &= lo - 1; if (nonpiv_idx[b] >= 0) mask |= 1ULL << nonpiv_idx[b]; }
        while (hi) { int b = __builtin_ctzll(hi); hi &= hi - 1; if (nonpiv_idx[64 + b] >= 0) mask |= 1ULL << nonpiv_idx[64 + b]; }
        piP[tpbit[i]] = mask;
    }

    // Build P[d][d] in C (microseconds!)
    uint64_t P[32][32];
    memset(P, 0, sizeof(P));
    for (int i = 1; i < d; i++) {
        uint64_t ilo = in->ulo[i], ihi = in->uhi[i];
        for (int j = i + 1; j < d; j++) {
            uint64_t plo = ilo & in->ulo[j];
            uint64_t phi = ihi & in->uhi[j];
            uint64_t pv = 0;
            while (plo) { int b = __builtin_ctzll(plo); plo &= plo - 1; pv ^= piP[b]; }
            while (phi) { int b = __builtin_ctzll(phi); phi &= phi - 1; pv ^= piP[64 + b]; }
            P[i][j] = P[j][i] = pv;
        }
    }

    int dm2 = d - 2;
    uint64_t n_tot = 1ULL << dm2;
    uint64_t row[32];
    memset(row, 0, sizeof(row));
    uint64_t a_cur = 0, prev_g = 0;
    int found = 0;
    for (uint64_t step = 0; step < n_tot; step++) {
        uint64_t g = step ^ (step >> 1);
        if (step > 0) {
            int bit = 1 + __builtin_ctzll(g ^ prev_g);
            a_cur ^= (1ULL << bit);
            for (int j = 1; j < d; j++) row[j] ^= P[bit][j];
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
                    uint64_t alo = 0, ahi = 0, blo_v = 0, bhi_v = 0;
                    uint64_t t1 = a_cur;
                    while (t1) { int i = __builtin_ctzll(t1); t1 &= t1 - 1; alo ^= in->ulo[i]; ahi ^= in->uhi[i]; }
                    uint64_t t2 = c;
                    while (t2) { int i = __builtin_ctzll(t2); t2 &= t2 - 1; blo_v ^= in->ulo[i]; bhi_v ^= in->uhi[i]; }
                    if (is_new_vec(alo & blo_v, ahi & bhi_v, ublo, ubhi, upbit, unb)) {
                        #pragma omp critical
                        {
                            printf("%d %llx %llx\n", idx, (unsigned long long)a_cur, (unsigned long long)c);
                            fflush(stdout);
                        }
                        found++;
                        if (found >= in->max_sols) return;
                    }
                }
            }
        }
    }
}

int main(void) {
    if (scanf("%d", &g_nT) != 1) return 1;
    for (int i = 0; i < g_nT; i++) scanf("%llx %llx", &g_tlo[i], &g_thi[i]);
    int N;
    if (scanf("%d", &N) != 1) return 1;
    TInst *arr = (TInst *)calloc((size_t)N, sizeof(TInst));
    for (int k = 0; k < N; k++) {
        if (scanf("%d %d", &arr[k].d, &arr[k].max_sols) != 2) return 2;
        for (int i = 0; i < arr[k].d; i++) scanf("%llx %llx", &arr[k].ulo[i], &arr[k].uhi[i]);
    }
    #pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < N; k++) {
        solve_inst(k, &arr[k]);
    }
    free(arr);
    return 0;
}
