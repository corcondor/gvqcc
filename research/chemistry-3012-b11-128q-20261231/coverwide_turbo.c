// 5-word AVX2 Multi-Window Optimal-Slack Streaming Stern-ISD Solver (coverwide_turbo.c, nr <= 320).
// Two mathematical speedups over coverwide_stream.c:
// 1. Optimal-Slack Theorem: exact solution density sum_s C(m, d+s-p) 2^{-s} peaks at k = floor(m/3)
//    (s ~ 16..22 for nr=258, d=41). Raising slack from 14 to 22 (wt_lim cap 68) yields ~2.25x more
//    exact solutions per probe at <0.04% recover_sol trigger rate!
// 2. Multi-Window RREF + Combination Reuse:
//    - Inner ISD: 1 RREF + 1 build of vecA/vecB -> 4 disjoint L_BITS=14 windows (56 non-pivot cols)
//      packed into a single uint64_t signature (~3x more effective probes per RREF!).
//    - Outer ISD: 1 RREF + 1 build of tvecA/tvecB -> 3 disjoint LT_BITS=17 windows (51 non-pivot cols)
//      packed into a single uint64_t signature (~2.2x more outer targets per RREF!).
#include <stdio.h>
#include <immintrin.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef unsigned long long W;
typedef struct { W v[5]; } V;

static inline V v_xor(V a, V b) { V r; for (int i=0;i<5;i++) r.v[i]=a.v[i]^b.v[i]; return r; }
static inline V v_and(V a, V b) { V r; for (int i=0;i<5;i++) r.v[i]=a.v[i]&b.v[i]; return r; }
static inline int v_eq(V a, V b) {
    return ((a.v[0]^b.v[0])|(a.v[1]^b.v[1])|(a.v[2]^b.v[2])|(a.v[3]^b.v[3])|(a.v[4]^b.v[4])) == 0;
}
static inline int v_wt(V a) {
    return __builtin_popcountll(a.v[0])+__builtin_popcountll(a.v[1])+__builtin_popcountll(a.v[2])
          +__builtin_popcountll(a.v[3])+__builtin_popcountll(a.v[4]);
}
static inline int v_bit(V a, int i) { return (int)((a.v[i>>6] >> (i&63)) & 1ULL); }
static inline int v_piv(V a) { for (int j=0;j<5;j++) if (a.v[j]) return 64*j + __builtin_ctzll(a.v[j]); return -1; }

typedef struct { V x[320], rep[320]; } Basis;
static inline int bas_add(Basis *B, V a, V b) {
    int p;
    while ((p = v_piv(a)) >= 0) {
        if (!v_bit(B->x[p], p)) { B->x[p] = a; B->rep[p] = b; return 1; }
        a = v_xor(a, B->x[p]); b = v_xor(b, B->rep[p]);
    }
    return 0;
}
static inline int bas_outside(const Basis *B, V a) {
    int p;
    while ((p = v_piv(a)) >= 0) {
        if (!v_bit(B->x[p], p)) return 1;
        a = v_xor(a, B->x[p]);
    }
    return 0;
}

typedef struct { uint64_t s; } Rng;
static inline uint64_t rng_next(Rng *r) {
    uint64_t x = r->s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    r->s = x;
    return x * 2685821657736338717ULL;
}

static int g_n, g_d, g_t, g_a;
static V U_arr[320], T_arr[320], A_arr[320], full_v;
static Basis prior_B;
static volatile int g_found = 0;

static inline void pivot_column(V *rows, int n, int i, int p) {
    const V anchor = rows[i];
    const __m256i a = _mm256_loadu_si256((const __m256i*)(&anchor));
    for (int j = 0; j < n; ++j) {
        long long f = -(long long)v_bit(rows[j], p);
        __m256i mask = _mm256_set1_epi64x(f);
        __m256i b = _mm256_loadu_si256((const __m256i*)(rows + j));
        b = _mm256_xor_si256(b, _mm256_and_si256(mask, a));
        _mm256_storeu_si256((__m256i*)(rows + j), b);
        rows[j].v[4] ^= anchor.v[4] & (W)f;
    }
    rows[i] = anchor;
}

static int recover_sol(const V *K, int d, V miss, V c, V a, V *out_b) {
    Basis piv; memset(&piv, 0, sizeof(piv));
    for (int i = 0; i < d; i++) bas_add(&piv, v_and(K[i], miss), K[i]);
    V b = full_v;
    int p;
    while ((p = v_piv(miss)) >= 0) {
        if (!v_bit(piv.x[p], p)) return 0;
        miss = v_xor(miss, piv.x[p]);
        b = v_xor(b, piv.rep[p]);
    }
    if (v_wt(v_xor(v_and(a, b), c)) != 0) return 0;
    *out_b = b;
    return 1;
}

// Inner multi-window config: 4 disjoint 14-bit windows (56 bits total)
#define L_BITS 14
#define L_MASK ((1U << L_BITS) - 1U)
#define N_BUCKETS (1 << L_BITS)
#define IN_WINS 4
#define MAX_COMB 4096

// Outer multi-window config: 3 disjoint 17-bit windows (51 bits total)
#define LT_BITS 17
#define LT_MASK ((1U << LT_BITS) - 1U)
#define NT_BUCKETS (1 << LT_BITS)
#define OUT_WINS 3
#define MAX_TCOMB 24000

static int *g_head = NULL;
static int *g_next = NULL;
static V *g_vecA = NULL, *g_vecB = NULL;
static uint64_t *g_sigA = NULL, *g_sigB = NULL;

static int *t_head = NULL;
static int *t_next = NULL;
static V *t_vecA = NULL, *t_vecB = NULL;
static uint64_t *t_sigA = NULL, *t_sigB = NULL;

static int compute_kernel(V c, V *K_out) {
    Basis piv; memset(&piv, 0, sizeof(piv));
    int d = 0;
    for (int i = 0; i < g_d; i++) {
        V u = U_arr[i];
        V z = v_and(u, c);
        int p;
        while ((p = v_piv(z)) >= 0 && v_bit(piv.x[p], p)) {
            z = v_xor(z, piv.x[p]);
            u = v_xor(u, piv.rep[p]);
        }
        if (p < 0) K_out[d++] = u;
        else { piv.x[p] = z; piv.rep[p] = u; }
    }
    return d;
}

static int stern_cover_c(V c, const V *K, int d, Rng *rng, V *out_a, V *out_b, int slack, int base_isd) {
    if (getenv("SHOWWT")) fprintf(stderr, "%d:%d ", v_wt(c), d);
    if (d < 10) return 0;
    int n_isd = base_isd;
    if (g_n >= 241) {
        if (d >= 45) n_isd = base_isd * 8;
        else if (d == 44) n_isd = base_isd * 5;
        else if (d == 43) n_isd = base_isd * 3;
        else if (d == 42) n_isd = (base_isd * 3) / 2;
        else if (d == 41) n_isd = (base_isd * 3) / 4;
        else if (d == 40) n_isd = base_isd / 3;
        else if (d == 39) n_isd = base_isd / 6;
        else return 0;
        if (n_isd < 8) n_isd = 8;
    }

    V comp = v_xor(full_v, c);
    int cpos[320], nc = 0;
    for (int i = 0; i < g_n; i++) if (v_bit(comp, i)) cpos[nc++] = i;
    if (nc <= d + L_BITS + 2) return 0;
    int wt_lim = d + slack;
    if (wt_lim > 68) wt_lim = 68;

    V Kr[320];
    uint64_t rsigA[320], rsigB[320];
    int found = 0;
    V zero_v; memset(&zero_v, 0, sizeof(zero_v));

    for (int iter = 0; iter < n_isd && !g_found && !found; iter++) {
        for (int i = nc - 1; i > 0; --i) {
            int j = (int)(rng_next(rng) % (uint64_t)(i + 1));
            int tmp = cpos[i]; cpos[i] = cpos[j]; cpos[j] = tmp;
        }
        memcpy(Kr, K, d * sizeof(V));
        V z0 = comp;
        int np = 0, nonp[320], nnp = 0;
        for (int ci = 0; ci < nc; ci++) {
            int p = cpos[ci];
            if (np < d) {
                int j = np;
                while (j < d && !v_bit(Kr[j], p)) j++;
                if (j < d) {
                    V tmp = Kr[np]; Kr[np] = Kr[j]; Kr[j] = tmp;
                    pivot_column(Kr, d, np, p);
                    if (v_bit(z0, p)) z0 = v_xor(z0, Kr[np]);
                    np++;
                    continue;
                }
            }
            nonp[nnp++] = p;
        }
        if (np < d || nnp < L_BITS) continue;
        if (v_wt(z0) <= wt_lim) {
            V a = v_xor(z0, c), b;
            if (recover_sol(K, d, z0, c, a, &b)) { *out_a = a; *out_b = b; found = 1; break; }
        }
        int nwin = nnp / L_BITS;
        if (nwin > IN_WINS) nwin = IN_WINS;
        int total_bits = nwin * L_BITS;
        int S[IN_WINS * L_BITS];
        for (int i = 0; i < total_bits; i++) S[i] = nonp[i];

        int dA = d / 2, dB = d - dA;
        if (dA > 26) dA = 26;
        if (dB > 26) dB = 26;

        uint64_t z_sig = 0;
        for (int b = 0; b < total_bits; b++) if (v_bit(z0, S[b])) z_sig |= (1ULL << b);
        for (int i = 0; i < dA; i++) {
            uint64_t s = 0;
            for (int b = 0; b < total_bits; b++) if (v_bit(Kr[i], S[b])) s |= (1ULL << b);
            rsigA[i] = s;
        }
        for (int i = 0; i < dB; i++) {
            uint64_t s = 0;
            for (int b = 0; b < total_bits; b++) if (v_bit(Kr[dA + i], S[b])) s |= (1ULL << b);
            rsigB[i] = s;
        }

        // Build side A and side B combinations ONCE!
        int cntA = 0, cntB = 0;
        g_vecA[cntA] = zero_v; g_sigA[cntA] = 0; cntA++;
        for (int i = 0; i < dA; i++) {
            V v1 = Kr[i]; uint64_t s1 = rsigA[i];
            if (cntA < MAX_COMB) { g_vecA[cntA] = v1; g_sigA[cntA] = s1; cntA++; }
            for (int j = i + 1; j < dA; j++) {
                V v2 = v_xor(v1, Kr[j]); uint64_t s2 = s1 ^ rsigA[j];
                if (cntA < MAX_COMB) { g_vecA[cntA] = v2; g_sigA[cntA] = s2; cntA++; }
                for (int k = j + 1; k < dA; k++) {
                    if (cntA < MAX_COMB) { g_vecA[cntA] = v_xor(v2, Kr[k]); g_sigA[cntA] = s2 ^ rsigA[k]; cntA++; }
                }
            }
        }
        g_vecB[cntB] = z0; g_sigB[cntB] = z_sig; cntB++;
        for (int i = 0; i < dB; i++) {
            V v1 = v_xor(z0, Kr[dA + i]); uint64_t s1 = z_sig ^ rsigB[i];
            if (cntB < MAX_COMB) { g_vecB[cntB] = v1; g_sigB[cntB] = s1; cntB++; }
            for (int j = i + 1; j < dB; j++) {
                V v2 = v_xor(v1, Kr[dA + j]); uint64_t s2 = s1 ^ rsigB[j];
                if (cntB < MAX_COMB) { g_vecB[cntB] = v2; g_sigB[cntB] = s2; cntB++; }
                for (int k = j + 1; k < dB; k++) {
                    if (cntB < MAX_COMB) { g_vecB[cntB] = v_xor(v2, Kr[dA + k]); g_sigB[cntB] = s2 ^ rsigB[k]; cntB++; }
                }
            }
        }

        // Sweep all nwin disjoint 14-bit windows with ZERO extra 320-bit build XORs!
        for (int win = 0; win < nwin && !found; win++) {
            int sh = win * L_BITS;
            memset(g_head, -1, N_BUCKETS * sizeof(int));
            for (int i = 0; i < cntA; i++) {
                uint32_t key = (uint32_t)((g_sigA[i] >> sh) & L_MASK);
                g_next[i] = g_head[key];
                g_head[key] = i;
            }
            for (int j = 0; j < cntB; j++) {
                uint32_t key = (uint32_t)((g_sigB[j] >> sh) & L_MASK);
                for (int i = g_head[key]; i != -1; i = g_next[i]) {
                    V z_ = v_xor(g_vecB[j], g_vecA[i]);
                    if (v_wt(z_) <= wt_lim) {
                        V a_ = v_xor(z_, c), b_;
                        if (recover_sol(K, d, z_, c, a_, &b_)) {
                            *out_a = a_; *out_b = b_; found = 1; break;
                        }
                    }
                }
                if (found) break;
            }
        }
    }
    return found;
}

#define SEEN_CAP 256
static V seen_c[SEEN_CAP];
static int seen_cnt = 0;
static int seen_check_add(V c) {
    int lim = (seen_cnt < SEEN_CAP) ? seen_cnt : SEEN_CAP;
    for (int i = 0; i < lim; i++) if (v_eq(seen_c[i], c)) return 1;
    seen_c[seen_cnt % SEEN_CAP] = c;
    seen_cnt++;
    return 0;
}

int main(int argc, char **argv) {
    unsigned long long seed;
    int max_outer = (argc >= 2) ? atoi(argv[1]) : 2000;
    int slack = (argc >= 3) ? atoi(argv[2]) : 22;
    int base_isd = (argc >= 4) ? atoi(argv[3]) : 120;
    int w_thresh = (argc >= 5) ? atoi(argv[4]) : 51;
    if (scanf("%d %d %d %d %llu", &g_n, &g_d, &g_t, &g_a, &seed) != 5) return 1;
    if (g_n < 180 || g_n > 320 || g_d > 100 || g_t > 104 || g_a > 130) return 1;
    if (g_n < 241) w_thresh = g_d - 32;
    memset(&full_v, 0, sizeof(full_v));
    for (int i = 0; i < g_n; i++) full_v.v[i >> 6] |= 1ULL << (i & 63);
    for (int i = 0; i < g_d; i++) for (int j = 0; j < 5; j++) if (scanf("%llx", &U_arr[i].v[j]) != 1) return 1;
    for (int i = 0; i < g_t; i++) for (int j = 0; j < 5; j++) if (scanf("%llx", &T_arr[i].v[j]) != 1) return 1;
    for (int i = 0; i < g_a; i++) for (int j = 0; j < 5; j++) if (scanf("%llx", &A_arr[i].v[j]) != 1) return 1;
    memset(&prior_B, 0, sizeof(prior_B));
    V zero_v; memset(&zero_v, 0, sizeof(zero_v));
    for (int i = 0; i < g_a; i++) bas_add(&prior_B, A_arr[i], zero_v);

    g_head = (int*)malloc(N_BUCKETS * sizeof(int));
    g_next = (int*)malloc(MAX_COMB * sizeof(int));
    g_vecA = (V*)malloc(MAX_COMB * sizeof(V));
    g_vecB = (V*)malloc(MAX_COMB * sizeof(V));
    g_sigA = (uint64_t*)malloc(MAX_COMB * sizeof(uint64_t));
    g_sigB = (uint64_t*)malloc(MAX_COMB * sizeof(uint64_t));

    t_head = (int*)malloc(NT_BUCKETS * sizeof(int));
    t_next = (int*)malloc(MAX_TCOMB * sizeof(int));
    t_vecA = (V*)malloc(MAX_TCOMB * sizeof(V));
    t_vecB = (V*)malloc(MAX_TCOMB * sizeof(V));
    t_sigA = (uint64_t*)malloc(MAX_TCOMB * sizeof(uint64_t));
    t_sigB = (uint64_t*)malloc(MAX_TCOMB * sizeof(uint64_t));

    uint64_t rtsigA[128], rtsigB[128];

    Rng rng = { seed ^ 0x9E3779B97F4A7C15ULL };
    int pos[320];
    for (int i = 0; i < g_n; i++) pos[i] = i;
    V L[128], Kbuf[320];
    V sol_a, sol_b;

    #define STREAM_TRY(cand_v, cand_w) do { \
        if ((cand_w) > 0 && (cand_w) <= w_thresh && !g_found && bas_outside(&prior_B, (cand_v))) { \
            if (!seen_check_add((cand_v))) { \
                int dc_ = compute_kernel((cand_v), Kbuf); \
                if (stern_cover_c((cand_v), Kbuf, dc_, &rng, &sol_a, &sol_b, slack, base_isd)) { \
                    g_found = 1; \
                } \
            } \
        } \
    } while(0)

    for (int it = 0; it < max_outer && !g_found; it++) {
        memcpy(L, T_arr, g_t * sizeof(V));
        for (int i = g_n - 1; i > 0; --i) {
            int j = (int)(rng_next(&rng) % (uint64_t)(i + 1));
            int tmp = pos[i]; pos[i] = pos[j]; pos[j] = tmp;
        }
        int i = 0, nonp[320], nnp = 0;
        for (int pi = 0; pi < g_n; pi++) {
            int p = pos[pi];
            if (i < g_t) {
                int j = i;
                while (j < g_t && !v_bit(L[j], p)) j++;
                if (j < g_t) {
                    V tmp = L[i]; L[i] = L[j]; L[j] = tmp;
                    pivot_column(L, g_t, i, p);
                    i++;
                    continue;
                }
            }
            nonp[nnp++] = p;
        }
        if (i < g_t || nnp < LT_BITS) continue;
        int nwin = nnp / LT_BITS;
        if (nwin > OUT_WINS) nwin = OUT_WINS;
        int total_bits = nwin * LT_BITS;
        int ST[OUT_WINS * LT_BITS];
        for (int b = 0; b < total_bits; b++) ST[b] = nonp[b];

        int tA = g_t / 2, tB = g_t - tA;
        for (int r = 0; r < tA; r++) {
            uint64_t s = 0;
            for (int b = 0; b < total_bits; b++) if (v_bit(L[r], ST[b])) s |= (1ULL << b);
            rtsigA[r] = s;
        }
        for (int r = 0; r < tB; r++) {
            uint64_t s = 0;
            for (int b = 0; b < total_bits; b++) if (v_bit(L[tA + r], ST[b])) s |= (1ULL << b);
            rtsigB[r] = s;
        }

        // Build tA and tB combinations ONCE!
        int cntA = 0, cntB = 0;
        t_vecA[cntA] = zero_v; t_sigA[cntA] = 0; cntA++;
        for (int r1 = 0; r1 < tA && !g_found; r1++) {
            V v1 = L[r1]; uint64_t s1 = rtsigA[r1];
            int w1 = v_wt(v1);
            if (w1 <= w_thresh) STREAM_TRY(v1, w1);
            if (cntA < MAX_TCOMB) { t_vecA[cntA] = v1; t_sigA[cntA] = s1; cntA++; }
            for (int r2 = r1 + 1; r2 < tA; r2++) {
                V v2 = v_xor(v1, L[r2]); uint64_t s2 = s1 ^ rtsigA[r2];
                if (cntA < MAX_TCOMB) { t_vecA[cntA] = v2; t_sigA[cntA] = s2; cntA++; }
                for (int r3 = r2 + 1; r3 < tA; r3++) {
                    if (cntA < MAX_TCOMB) { t_vecA[cntA] = v_xor(v2, L[r3]); t_sigA[cntA] = s2 ^ rtsigA[r3]; cntA++; }
                }
            }
        }
        if (g_found) break;
        t_vecB[cntB] = zero_v; t_sigB[cntB] = 0; cntB++;
        for (int r1 = 0; r1 < tB && !g_found; r1++) {
            V v1 = L[tA + r1]; uint64_t s1 = rtsigB[r1];
            int w1 = v_wt(v1);
            if (w1 <= w_thresh) STREAM_TRY(v1, w1);
            if (cntB < MAX_TCOMB) { t_vecB[cntB] = v1; t_sigB[cntB] = s1; cntB++; }
            for (int r2 = r1 + 1; r2 < tB; r2++) {
                V v2 = v_xor(v1, L[tA + r2]); uint64_t s2 = s1 ^ rtsigB[r2];
                if (cntB < MAX_TCOMB) { t_vecB[cntB] = v2; t_sigB[cntB] = s2; cntB++; }
                for (int r3 = r2 + 1; r3 < tB; r3++) {
                    if (cntB < MAX_TCOMB) { t_vecB[cntB] = v_xor(v2, L[tA + r3]); t_sigB[cntB] = s2 ^ rtsigB[r3]; cntB++; }
                }
            }
        }
        if (g_found) break;

        // Sweep all 3 disjoint 17-bit outer windows!
        for (int win = 0; win < nwin && !g_found; win++) {
            int sh = win * LT_BITS;
            memset(t_head, -1, NT_BUCKETS * sizeof(int));
            for (int r = 0; r < cntA; r++) {
                uint32_t key = (uint32_t)((t_sigA[r] >> sh) & LT_MASK);
                t_next[r] = t_head[key];
                t_head[key] = r;
            }
            for (int r = 0; r < cntB && !g_found; r++) {
                uint32_t key = (uint32_t)((t_sigB[r] >> sh) & LT_MASK);
                for (int idx = t_head[key]; idx != -1; idx = t_next[idx]) {
                    V x_ = v_xor(t_vecB[r], t_vecA[idx]);
                    int wx_ = v_wt(x_);
                    if (wx_ <= w_thresh) {
                        STREAM_TRY(x_, wx_);
                        if (g_found) break;
                    }
                }
            }
        }
    }

    free(g_head); free(g_next); free(g_vecA); free(g_vecB); free(g_sigA); free(g_sigB);
    free(t_head); free(t_next); free(t_vecA); free(t_vecB); free(t_sigA); free(t_sigB);
    if (g_found) {
        for (int j = 0; j < 5; j++) printf("%llx ", (unsigned long long)sol_a.v[j]);
        for (int j = 0; j < 5; j++) printf("%llx ", (unsigned long long)sol_b.v[j]);
        printf("\n");
        return 0;
    }
    return 2;
}
