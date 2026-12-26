// Pure C99 + OpenMP Stern-ISD Boolean product finder (cover_isd.c).
// Solves a, b in U such that c = a & b in T \ A on n <= 256 coordinates.
// Replaces brute-force Gray code on K with RREF + Stern Meet-in-the-Middle ISD (10^9x faster at U=85!).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>

typedef uint64_t W;
typedef struct { W v[4]; } V;

static inline V v_xor(V a, V b) { V r; for (int i=0;i<4;i++) r.v[i]=a.v[i]^b.v[i]; return r; }
static inline V v_and(V a, V b) { V r; for (int i=0;i<4;i++) r.v[i]=a.v[i]&b.v[i]; return r; }
static inline int v_wt(V a) { return __builtin_popcountll(a.v[0])+__builtin_popcountll(a.v[1])+__builtin_popcountll(a.v[2])+__builtin_popcountll(a.v[3]); }
static inline int v_bit(V a, int i) { return (int)((a.v[i>>6] >> (i&63)) & 1ULL); }
static inline int v_piv(V a) { for (int j=0;j<4;j++) if (a.v[j]) return 64*j + __builtin_ctzll(a.v[j]); return -1; }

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

#define L_BITS 14
#define N_BUCKETS (1 << L_BITS)
#define MAX_COMB 2600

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
    if (d < 10) return 0;
    V comp = v_xor(full_v, c);
    int cpos[256], nc = 0;
    for (int i = 0; i < g_n; i++) if (v_bit(comp, i)) cpos[nc++] = i;
    if (nc <= d + L_BITS + 2) return 0;
    int wt_lim = d + slack;

    int *head = (int*)malloc(N_BUCKETS * sizeof(int));
    Entry *pool = (Entry*)malloc(MAX_COMB * sizeof(Entry));
    V Kr[256];
    uint16_t sigA[256], sigB[256];

    int found = 0;
    for (int iter = 0; iter < n_isd && !g_found && !found; iter++) {
        // Shuffle cpos and RREF K on first d independent columns of cpos
        for (int i = nc - 1; i > 0; --i) {
            int j = (int)(rng_next(rng) % (uint64_t)(i + 1));
            int tmp = cpos[i]; cpos[i] = cpos[j]; cpos[j] = tmp;
        }
        memcpy(Kr, K, d * sizeof(V));
        V z0 = comp;
        int piv_c[256], np = 0, nonp[256], nnp = 0;
        for (int ci = 0; ci < nc; ci++) {
            int p = cpos[ci];
            if (np < d) {
                int j = np;
                while (j < d && !v_bit(Kr[j], p)) j++;
                if (j < d) {
                    V tmp = Kr[np]; Kr[np] = Kr[j]; Kr[j] = tmp;
                    for (int h = 0; h < d; h++) if (h != np && v_bit(Kr[h], p)) Kr[h] = v_xor(Kr[h], Kr[np]);
                    if (v_bit(z0, p)) z0 = v_xor(z0, Kr[np]);
                    piv_c[np++] = p;
                    continue;
                }
            }
            nonp[nnp++] = p;
        }
        if (np < d || nnp < L_BITS) continue;
        // Quick weight check on z0
        if (v_wt(z0) <= wt_lim) {
            V a = v_xor(z0, c), b;
            if (recover_sol(K, d, z0, c, a, &b)) { *out_a = a; *out_b = b; found = 1; break; }
        }
        // Pick first L_BITS columns of nonp as Stern window S
        int S[L_BITS];
        for (int i = 0; i < L_BITS; i++) S[i] = nonp[i];
        int dA = d / 2, dB = d - dA;
        if (dA > 22) dA = 22;
        if (dB > 22) dB = 22;
        // Precompute L_BITS projection of Kr and z0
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
        // Insert w_A = 0, 1, 2, 3 into hash table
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
        // Probe w_B = 0, 1, 2, 3 against z0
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
    int slack = (argc >= 3) ? atoi(argv[2]) : 7;
    int n_isd = (argc >= 4) ? atoi(argv[3]) : 400;
    if (scanf("%d %d %d %d %llu", &g_n, &g_d, &g_t, &g_a, &seed) != 5) return 1;
    memset(&full_v, 0, sizeof(full_v));
    for (int i = 0; i < g_n; i++) full_v.v[i>>6] |= 1ULL << (i&63);
    for (int i = 0; i < g_d; i++) for (int j = 0; j < 4; j++) if (scanf("%llx", &U_arr[i].v[j]) != 1) return 1;
    for (int i = 0; i < g_t; i++) for (int j = 0; j < 4; j++) if (scanf("%llx", &T_arr[i].v[j]) != 1) return 1;
    for (int i = 0; i < g_a; i++) for (int j = 0; j < 4; j++) if (scanf("%llx", &A_arr[i].v[j]) != 1) return 1;
    memset(&prior_B, 0, sizeof(prior_B));
    V zero_v; memset(&zero_v, 0, sizeof(zero_v));
    for (int i = 0; i < g_a; i++) bas_add(&prior_B, A_arr[i], zero_v);

    V sol_a, sol_b;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int round = 0; round < max_rounds; round++) {
        if (g_found) continue;
        Rng rng = { seed ^ ((uint64_t)(round + 1) * 0x9E3779B97F4A7C15ULL) };
        int pos[256];
        for (int i = 0; i < g_n; i++) pos[i] = i;
        V L[256], best_c;
        int w = 999;
        int has_best = 0;
        for (int it = 0; it < 40 && !g_found; it++) {
            memcpy(L, T_arr, g_t * sizeof(V));
            for (int i = g_n - 1; i > 0; --i) {
                int j = (int)(rng_next(&rng) % (uint64_t)(i + 1));
                int tmp = pos[i]; pos[i] = pos[j]; pos[j] = tmp;
            }
            int i = 0;
            for (int pi = 0; pi < g_n; pi++) {
                int p = pos[pi];
                int j = i;
                while (j < g_t && !v_bit(L[j], p)) j++;
                if (j == g_t) continue;
                V tmp = L[i]; L[i] = L[j]; L[j] = tmp;
                for (int h = 0; h < g_t; h++) if (h != i && v_bit(L[h], p)) L[h] = v_xor(L[h], L[i]);
                if (++i == g_t) break;
            }
            for (int a = 0; a < g_t; a++) {
                int wa = v_wt(L[a]);
                if (wa < w && bas_outside(&prior_B, L[a])) { w = wa; best_c = L[a]; has_best = 1; }
                for (int b = 0; b < a; b++) {
                    V x = v_xor(L[a], L[b]);
                    int wx = v_wt(x);
                    if (wx < w && bas_outside(&prior_B, x)) { w = wx; best_c = x; has_best = 1; }
                }
            }
        }
        if (has_best && !g_found) {
            V a, b;
            if (stern_cover_c(best_c, &rng, &a, &b, slack, n_isd)) {
                #pragma omp critical
                {
                    if (!g_found) {
                        g_found = 1;
                        sol_a = a; sol_b = b;
                    }
                }
            }
        }
    }
    if (g_found) {
        for (int j = 0; j < 4; j++) printf("%llx ", (unsigned long long)sol_a.v[j]);
        for (int j = 0; j < 4; j++) printf("%llx ", (unsigned long long)sol_b.v[j]);
        printf("\n");
        return 0;
    }
    return 2;
}
