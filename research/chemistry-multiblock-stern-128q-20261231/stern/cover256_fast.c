// Enhanced Stern-ISD Boolean product finder (cover256_fast.c):
// Fixes cover256.c's hardcoded d<39 kill switch for dim(U)=86 at nr=249,
// uses 12-bit Stern MITM outer search on T to find lower-weight c in T \ A,
// and runs inner Stern-ISD on the top distinct low-weight c's per round.
#include <stdio.h>
#include <immintrin.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef unsigned long long W;
typedef struct { W v[4]; } V;

static inline V v_xor(V a, V b) { V r; for (int i=0;i<4;i++) r.v[i]=a.v[i]^b.v[i]; return r; }
static inline V v_and(V a, V b) { V r; for (int i=0;i<4;i++) r.v[i]=a.v[i]&b.v[i]; return r; }
static inline int v_wt(V a) { return __builtin_popcountll(a.v[0])+__builtin_popcountll(a.v[1])+__builtin_popcountll(a.v[2])+__builtin_popcountll(a.v[3]); }
static inline int v_bit(V a, int i) { return (int)((a.v[i>>6] >> (i&63)) & 1ULL); }
static inline int v_piv(V a) { for (int j=0;j<4;j++) if (a.v[j]) return 64*j + __builtin_ctzll(a.v[j]); return -1; }
static inline int v_eq(V a, V b) { return ((a.v[0]^b.v[0])|(a.v[1]^b.v[1])|(a.v[2]^b.v[2])|(a.v[3]^b.v[3])) == 0; }

typedef struct { V x[256], rep[256]; } Basis;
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
static V U_arr[256], T_arr[256], A_arr[256], full_v;
static Basis prior_B;
static volatile int g_found = 0;

static inline void pivot_column(V *rows, int n, int i, int p) {
    const V anchor = rows[i];
    const __m256i a = _mm256_loadu_si256((const __m256i*)(&anchor));
    for (int j = 0; j < n; ++j) {
        __m256i mask = _mm256_set1_epi64x(-(long long)v_bit(rows[j], p));
        __m256i b = _mm256_loadu_si256((const __m256i*)(rows + j));
        b = _mm256_xor_si256(b, _mm256_and_si256(mask, a));
        _mm256_storeu_si256((__m256i*)(rows + j), b);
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

#define L_BITS 11
#define N_BUCKETS (1 << L_BITS)
#define MAX_COMB 3500

#define LT_BITS 15
#define NT_BUCKETS (1 << LT_BITS)
#define MAX_TCOMB 24000

typedef struct {
    V vec;
    int next;
} Entry;

static int stern_cover_c(V c, Rng *rng, V *out_a, V *out_b, int slack, int n_isd) {
    Basis piv; memset(&piv, 0, sizeof(piv));
    V K[256]; int d = 0;
    for (int i = 0; i < g_d; i++) {
        V u = U_arr[i];
        V z = v_and(u, c);
        int p;
        while ((p = v_piv(z)) >= 0 && v_bit(piv.x[p], p)) {
            z = v_xor(z, piv.x[p]);
            u = v_xor(u, piv.rep[p]);
        }
        if (p < 0) K[d++] = u;
        else { piv.x[p] = z; piv.rep[p] = u; }
    }
    if (getenv("SHOWWT")) fprintf(stderr, "%d:%d ", v_wt(c), d);
    if (d < 10) return 0;
    int min_d = (g_n >= 241) ? (g_d - 50) : 10;
    if (min_d < 34) min_d = 34;
    if (g_n >= 241 && d < min_d) return 0;
    if (d >= 44) n_isd *= 4;
    else if (d >= 40) n_isd *= 2;
    else if (d <= 36) n_isd = (n_isd + 3) / 4;

    V comp = v_xor(full_v, c);
    int cpos[256], nc = 0;
    for (int i = 0; i < g_n; i++) if (v_bit(comp, i)) cpos[nc++] = i;
    if (nc <= d + L_BITS + 2) return 0;
    int wt_lim = d + slack;
    if (wt_lim > 60) wt_lim = 60;

    int *head = (int*)malloc(N_BUCKETS * sizeof(int));
    Entry *pool = (Entry*)malloc(MAX_COMB * sizeof(Entry));
    V Kr[256];
    uint16_t sigA[256], sigB[256];

    int found = 0;
    for (int iter = 0; iter < n_isd && !g_found && !found; iter++) {
        for (int i = nc - 1; i > 0; --i) {
            int j = (int)(rng_next(rng) % (uint64_t)(i + 1));
            int tmp = cpos[i]; cpos[i] = cpos[j]; cpos[j] = tmp;
        }
        memcpy(Kr, K, d * sizeof(V));
        V z0 = comp;
        int np = 0, nonp[256], nnp = 0;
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
        int S[L_BITS];
        for (int i = 0; i < L_BITS; i++) S[i] = nonp[i];
        int dA = d / 2, dB = d - dA;
        if (dA > 24) dA = 24;
        if (dB > 24) dB = 24;
        uint16_t z_sig = 0;
        for (int b = 0; b < L_BITS; b++) if (v_bit(z0, S[b])) z_sig |= (uint16_t)(1U << b);
        for (int i = 0; i < dA; i++) {
            uint16_t s = 0;
            for (int b = 0; b < L_BITS; b++) if (v_bit(Kr[i], S[b])) s |= (uint16_t)(1U << b);
            sigA[i] = s;
        }
        for (int i = 0; i < dB; i++) {
            uint16_t s = 0;
            for (int b = 0; b < L_BITS; b++) if (v_bit(Kr[dA + i], S[b])) s |= (uint16_t)(1U << b);
            sigB[i] = s;
        }
        memset(head, -1, N_BUCKETS * sizeof(int));
        int cnt = 0;
        V zero_v; memset(&zero_v, 0, sizeof(zero_v));
        #define ADD_A(v_, s_) do { if (cnt < MAX_COMB) { pool[cnt].vec = (v_); pool[cnt].next = head[s_]; head[s_] = cnt++; } } while(0)
        ADD_A(zero_v, 0);
        for (int i = 0; i < dA; i++) {
            V v1 = Kr[i]; uint16_t s1 = sigA[i];
            ADD_A(v1, s1);
            for (int j = i + 1; j < dA; j++) {
                V v2 = v_xor(v1, Kr[j]); uint16_t s2 = s1 ^ sigA[j];
                ADD_A(v2, s2);
                for (int k = j + 1; k < dA; k++) {
                    ADD_A(v_xor(v2, Kr[k]), s2 ^ sigA[k]);
                }
            }
        }
        #define PROBE_B(v_, s_) do { \
            uint16_t key_ = (s_) ^ z_sig; \
            for (int idx_ = head[key_]; idx_ != -1; idx_ = pool[idx_].next) { \
                V z_ = v_xor(v_xor(z0, (v_)), pool[idx_].vec); \
                if (v_wt(z_) <= wt_lim) { \
                    V a_ = v_xor(z_, c), b_; \
                    if (recover_sol(K, d, z_, c, a_, &b_)) { *out_a = a_; *out_b = b_; found = 1; goto done_iter; } \
                } \
            } \
        } while(0)
        PROBE_B(zero_v, 0);
        for (int i = 0; i < dB; i++) {
            V v1 = Kr[dA + i]; uint16_t s1 = sigB[i];
            PROBE_B(v1, s1);
            for (int j = i + 1; j < dB; j++) {
                V v2 = v_xor(v1, Kr[dA + j]); uint16_t s2 = s1 ^ sigB[j];
                PROBE_B(v2, s2);
                for (int k = j + 1; k < dB; k++) {
                    PROBE_B(v_xor(v2, Kr[dA + k]), s2 ^ sigB[k]);
                }
            }
        }
        done_iter:;
    }
    free(head); free(pool);
    return found;
}

int main(int argc, char **argv) {
    unsigned long long seed;
    int max_rounds = (argc >= 2) ? atoi(argv[1]) : 400;
    int slack = (argc >= 3) ? atoi(argv[2]) : 11;
    int n_isd = (argc >= 4) ? atoi(argv[3]) : 110;
    int outer_iters = (argc >= 5) ? atoi(argv[4]) : 50;
    if (scanf("%d %d %d %d %llu", &g_n, &g_d, &g_t, &g_a, &seed) != 5) return 1;
    if (g_n < 180 || g_n > 256 || g_d > 94 || g_t > 96 || g_a > 126) return 1;
    memset(&full_v, 0, sizeof(full_v));
    for (int i = 0; i < g_n; i++) full_v.v[i >> 6] |= 1ULL << (i & 63);
    for (int i = 0; i < g_d; i++) for (int j = 0; j < 4; j++) if (scanf("%llx", &U_arr[i].v[j]) != 1) return 1;
    for (int i = 0; i < g_t; i++) for (int j = 0; j < 4; j++) if (scanf("%llx", &T_arr[i].v[j]) != 1) return 1;
    for (int i = 0; i < g_a; i++) for (int j = 0; j < 4; j++) if (scanf("%llx", &A_arr[i].v[j]) != 1) return 1;
    memset(&prior_B, 0, sizeof(prior_B));
    V zero_v; memset(&zero_v, 0, sizeof(zero_v));
    for (int i = 0; i < g_a; i++) bas_add(&prior_B, A_arr[i], zero_v);

    int *thead = (int*)malloc(NT_BUCKETS * sizeof(int));
    Entry *tpool = (Entry*)malloc(MAX_TCOMB * sizeof(Entry));
    uint16_t tsigA[128], tsigB[128];

    V sol_a, sol_b;
    for (int round = 0; round < max_rounds && !g_found; round++) {
        Rng rng = { seed ^ ((uint64_t)(round + 1) * 0x9E3779B97F4A7C15ULL) };
        int pos[256];
        for (int i = 0; i < g_n; i++) pos[i] = i;
        V L[256], best_c;
        int w = 999;
        int has_best = 0;
        // Outer Stern-MITM on T: w_A <= 3 (subset), w_B <= 2 on 12-bit zero window!
        for (int it = 0; it < outer_iters && !g_found; it++) {
            memcpy(L, T_arr, g_t * sizeof(V));
            for (int i = g_n - 1; i > 0; --i) {
                int j = (int)(rng_next(&rng) % (uint64_t)(i + 1));
                int tmp = pos[i]; pos[i] = pos[j]; pos[j] = tmp;
            }
            int i = 0, nonp[256], nnp = 0;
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
            int ST[LT_BITS];
            for (int b = 0; b < LT_BITS; b++) ST[b] = nonp[b];
            int tA = g_t / 2, tB = g_t - tA;
            for (int r = 0; r < tA; r++) {
                uint16_t s = 0;
                for (int b = 0; b < LT_BITS; b++) if (v_bit(L[r], ST[b])) s |= (uint16_t)(1U << b);
                tsigA[r] = s;
            }
            for (int r = 0; r < tB; r++) {
                uint16_t s = 0;
                for (int b = 0; b < LT_BITS; b++) if (v_bit(L[tA + r], ST[b])) s |= (uint16_t)(1U << b);
                tsigB[r] = s;
            }
            memset(thead, -1, NT_BUCKETS * sizeof(int));
            int tcnt = 0;
            #define ADD_TA(v_, s_) do { if (tcnt < MAX_TCOMB) { tpool[tcnt].vec = (v_); tpool[tcnt].next = thead[s_]; thead[s_] = tcnt++; } } while(0)
            ADD_TA(zero_v, 0);
            for (int r1 = 0; r1 < tA; r1++) {
                V v1 = L[r1]; uint16_t s1 = tsigA[r1];
                int w1 = v_wt(v1);
                if (w1 < w && bas_outside(&prior_B, v1)) { w = w1; best_c = v1; has_best = 1; }
                ADD_TA(v1, s1);
                for (int r2 = r1 + 1; r2 < tA; r2++) {
                    V v2 = v_xor(v1, L[r2]); uint16_t s2 = s1 ^ tsigA[r2];
                    ADD_TA(v2, s2);
                    // Add weight-3 on first 34 rows of A (5984 extra combos -> fills 15-bit table nicely!)
                    if (r2 < 34) {
                        for (int r3 = r2 + 1; r3 < 34; r3++) {
                            ADD_TA(v_xor(v2, L[r3]), s2 ^ tsigA[r3]);
                        }
                    }
                }
            }
            #define PROBE_TB(v_, s_) do { \
                for (int idx_ = thead[s_]; idx_ != -1; idx_ = tpool[idx_].next) { \
                    V x_ = v_xor((v_), tpool[idx_].vec); \
                    int wx_ = v_wt(x_); \
                    if (wx_ > 0 && wx_ < w && bas_outside(&prior_B, x_)) { w = wx_; best_c = x_; has_best = 1; } \
                } \
            } while(0)
            PROBE_TB(zero_v, 0);
            for (int r1 = 0; r1 < tB; r1++) {
                V v1 = L[tA + r1]; uint16_t s1 = tsigB[r1];
                int w1 = v_wt(v1);
                if (w1 < w && bas_outside(&prior_B, v1)) { w = w1; best_c = v1; has_best = 1; }
                PROBE_TB(v1, s1);
                for (int r2 = r1 + 1; r2 < tB; r2++) {
                    V v2 = v_xor(v1, L[tA + r2]); uint16_t s2 = s1 ^ tsigB[r2];
                    PROBE_TB(v2, s2);
                    if (r2 < 34) {
                        for (int r3 = r2 + 1; r3 < 34; r3++) {
                            PROBE_TB(v_xor(v2, L[tA + r3]), s2 ^ tsigB[r3]);
                        }
                    }
                }
            }
        }
        if (has_best && !g_found) {
            V a, b;
            if (stern_cover_c(best_c, &rng, &a, &b, slack, n_isd)) {
                g_found = 1;
                sol_a = a; sol_b = b;
            }
        }
    }
    free(thead); free(tpool);
    if (g_found) {
        for (int j = 0; j < 4; j++) printf("%llx ", (unsigned long long)sol_a.v[j]);
        for (int j = 0; j < 4; j++) printf("%llx ", (unsigned long long)sol_b.v[j]);
        printf("\n");
        return 0;
    }
    return 2;
}
