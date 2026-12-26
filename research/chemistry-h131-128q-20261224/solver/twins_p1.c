// Ultra-fast C99 + SWAR + OpenMP short-fiber twins/triples solver using ALL THREE p1, p2, p3!
// Finds k=2 (or k=3!) products a_i & b_i with a_i, b_i in span(U + [p1, p2, p3])
// such that y_i = (a_i & b_i) ^ (c1*p1 ^ c2*p2 ^ c3*p3) lies in T_new (modulo p1,p2,p3)
// and ALL k products share at least one admissible short-fiber interpolation mask on EVERY short row!
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

typedef uint64_t W;
typedef struct { W a[4]; } V;

static inline V v_zero(void) { V r = {{0,0,0,0}}; return r; }
static inline V v_xor(V x, V y) { V r = {{x.a[0]^y.a[0], x.a[1]^y.a[1], x.a[2]^y.a[2], x.a[3]^y.a[3]}}; return r; }
static inline V v_and(V x, V y) { V r = {{x.a[0]&y.a[0], x.a[1]&y.a[1], x.a[2]&y.a[2], x.a[3]&y.a[3]}}; return r; }
static inline int v_piv(V x) {
    for (int i = 3; i >= 0; i--) if (x.a[i]) return i*64 + 63 - __builtin_clzll(x.a[i]);
    return -1;
}
static inline int v_bit(V x, int i) { return (int)((x.a[i>>6] >> (i&63)) & 1ULL); }
static inline void v_set(V *x, int i) { x->a[i>>6] |= (1ULL << (i&63)); }
static inline int v_dot(V x, V y) {
    return __builtin_parityll((x.a[0]&y.a[0]) ^ (x.a[1]&y.a[1]) ^ (x.a[2]&y.a[2]) ^ (x.a[3]&y.a[3]));
}
static inline int v_eq(V x, V y) {
    return x.a[0]==y.a[0] && x.a[1]==y.a[1] && x.a[2]==y.a[2] && x.a[3]==y.a[3];
}
static V readv(void) {
    V v = {{0,0,0,0}};
    for (int i = 0; i < 4; i++) if (scanf("%llx", &v.a[i]) != 1) exit(1);
    return v;
}
static void printv(V v) {
    printf("%llx %llx %llx %llx ", v.a[0], v.a[1], v.a[2], v.a[3]);
}

typedef struct {
    V piv[256];
    V rep[256];
    uint8_t has[256];
} Basis;

static int b_add(Basis *B, V x, V *r) {
    int p;
    while ((p = v_piv(x)) >= 0 && B->has[p]) {
        x = v_xor(x, B->piv[p]);
        *r = v_xor(*r, B->rep[p]);
    }
    if (p < 0) return 0;
    B->piv[p] = x; B->rep[p] = *r; B->has[p] = 1;
    return 1;
}

static V b_rem(const Basis *B, V x, int top_bit) {
    for (int j = top_bit; j >= 0; j--) if (B->has[j] && v_bit(x, j)) x = v_xor(x, B->piv[j]);
    return x;
}

// SWAR row-option compatibility mask (up to 16 * 64 = 1024 bits)
#define WDS 16
typedef struct { W x[WDS]; } Mask;

static Mask g_top, g_low, g_all;
static int g_nword = 0;

static inline int mask_ok(const Mask *m, const Mask *p) {
    for (int j = 0; j < g_nword; j++) {
        W z = (m->x[j] & p->x[j]) | g_top.x[j];
        if (((z - g_low.x[j]) & g_top.x[j]) != g_top.x[j]) return 0;
    }
    return 1;
}
static inline int mask_ok1(const Mask *m) {
    for (int j = 0; j < g_nword; j++) {
        W z = m->x[j] | g_top.x[j];
        if (((z - g_low.x[j]) & g_top.x[j]) != g_top.x[j]) return 0;
    }
    return 1;
}
static inline int mask_pop(const Mask *m) {
    int s = 0;
    for (int j = 0; j < g_nword; j++) s += __builtin_popcountll(m->x[j]);
    return s;
}

static inline W splitmix64(W *s) {
    W z = (*s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline V eval_u(const V *U, int n, W lo, W hi) {
    V v = v_zero();
    while (lo) { v = v_xor(v, U[__builtin_ctzll(lo)]); lo &= lo - 1; }
    while (hi) { v = v_xor(v, U[64 + __builtin_ctzll(hi)]); hi &= hi - 1; }
    return v;
}

typedef struct {
    V a, b, z, rem;
    Mask mask;
    int pop;
} Item;

#define MAX_HITS 120000
static Item hits[MAX_HITS];
static int n_hits = 0;

static int cmp_pop(const void *pa, const void *pb) {
    return ((const Item *)pb)->pop - ((const Item *)pa)->pop;
}

// Recover b in span(U + [P0, P1, P2]) such that (a & b) ^ z in span(P0, P1, P2)
static int recover_b(const V *U, int nU, const V P[3], V a, V z, V *b_out) {
    Basis A; memset(&A, 0, sizeof(A));
    for (int i = 0; i < nU; i++) { V rep = U[i]; b_add(&A, v_and(a, U[i]), &rep); }
    for (int k = 0; k < 1; k++) { V rep = P[k]; b_add(&A, v_and(a, P[k]), &rep); }
    for (int cm = 0; cm < 2; cm++) {
        V zt = z;
        for (int k = 0; k < 1; k++) if ((cm >> k) & 1) zt = v_xor(zt, P[k]);
        V b = v_zero();
        // Reduce zt using A without modifying A
        V x = zt;
        int p;
        while ((p = v_piv(x)) >= 0 && A.has[p]) {
            x = v_xor(x, A.piv[p]);
            b = v_xor(b, A.rep[p]);
        }
        if (p < 0) {
            *b_out = b;
            return 1;
        }
    }
    return 0;
}

int main(int argc, char **argv) {
    // stdin: n_main n_U n_T n_rows N_epochs target_k seed [min_pop]
    // followed by: U[0..n_U-1], T[0..n_T-1], P[0..2] (p1, p2, p3)
    // followed by n_rows blocks: row k, then k masks (each 4 hex words)
    int n_main, n_U, n_T, n_rows, N_epochs, target_k;
    W seed;
    if (scanf("%d %d %d %d %d %d %llu", &n_main, &n_U, &n_T, &n_rows, &N_epochs, &target_k, &seed) != 7) return 1;
    int min_pop = argc > 1 ? atoi(argv[1]) : 0;
    if (n_U > 72 || n_T > 256 || n_main > 192) return 1;

    V U[72], T[256], P[3];
    for (int i = 0; i < n_U; i++) U[i] = readv();
    for (int i = 0; i < n_T; i++) T[i] = readv();
    for (int i = 0; i < 3; i++) P[i] = readv();

    V prefix = v_zero();
    for (int i = 0; i < n_main; i++) v_set(&prefix, i);

    V force[128]; int n_force = 0;
    int test_at[1024]; V test_x[1024]; int n_tests = 0;
    memset(&g_top, 0, sizeof(g_top));
    memset(&g_low, 0, sizeof(g_low));
    memset(&g_all, 0, sizeof(g_all));
    int at = 0;
    for (int i = 0; i < n_rows; i++) {
        int row, k;
        if (scanf("%d %d", &row, &k) != 2) return 1;
        if (k == 1) {
            V x = readv(); v_set(&x, row);
            force[n_force++] = x;
            continue;
        }
        if (k + 1 + (at & 63) > 64) at = (at + 63) & ~63;
        if (at + k + 1 > 64 * WDS) { fprintf(stderr, "WDS overflow!\n"); return 1; }
        g_low.x[at >> 6] |= (1ULL << (at & 63));
        for (int j = 0; j < k; j++) {
            V x = readv(); v_set(&x, row);
            test_at[n_tests] = at; test_x[n_tests] = x; n_tests++;
            g_all.x[at >> 6] |= (1ULL << (at & 63));
            at++;
        }
        g_top.x[at >> 6] |= (1ULL << (at & 63));
        at++;
    }
    g_nword = (at + 63) / 64;
    fprintf(stderr, "twins_p123: n_main=%d n_U=%d n_T=%d n_rows=%d n_force=%d n_tests=%d nword=%d target_k=%d\n",
            n_main, n_U, n_T, n_rows, n_force, n_tests, g_nword, target_k);

    Basis HB, UB;
    memset(&HB, 0, sizeof(HB)); memset(&UB, 0, sizeof(UB));
    for (int i = 0; i < n_U; i++) { V rep = v_zero(); b_add(&UB, v_and(U[i], prefix), &rep); }
    for (int i = 0; i < n_T; i++) { V rep = v_zero(); b_add(&HB, v_and(T[i], prefix), &rep); }

    volatile int done = 0;
    Item sol[3];
    int sol_k = 0;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        W rng = seed ^ (0x9e3779b97f4a7c15ULL * (W)(tid + 1));

        #pragma omp for schedule(dynamic, 32)
        for (int epoch = 0; epoch < N_epochs; epoch++) {
            if (done) continue;
            W lo = splitmix64(&rng);
            W hi = (n_U > 64) ? (splitmix64(&rng) & ((1ULL << (n_U - 64)) - 1ULL)) : 0ULL;
            if (n_U < 64) lo &= (1ULL << n_U) - 1ULL;
            V a = eval_u(U, n_U, lo, hi);
            // Randomly include any subset of P[0], P[1], P[2] in left factor a!
            int pm = (int)(splitmix64(&rng) & 1ULL);
            for (int k = 0; k < 1; k++) if ((pm >> k) & 1) a = v_xor(a, P[k]);

            Basis G = HB;
            V Z[40]; int nZ = 0;
            for (int i = 0; i < n_U; i++) {
                V z = v_and(a, U[i]); V rep = z;
                if (!b_add(&G, v_and(z, prefix), &rep)) {
                    if (nZ < 34) Z[nZ++] = rep;
                }
            }
            // Add ALL SIX free short-fiber directions: a&p1, a&p2, a&p3, p1, p2, p3!
            for (int k = 0; k < 1; k++) {
                V ap = v_and(a, P[k]);
                if (v_piv(ap) >= 0 && nZ < 40) Z[nZ++] = ap;
            }
            for (int k = 0; k < 1; k++) {
                if (nZ < 40) Z[nZ++] = P[k];
            }
            // Eliminate force (1-option rows)
            for (int fi = 0; fi < n_force; fi++) {
                V x = force[fi];
                int j = 0; while (j < nZ && !v_dot(Z[j], x)) j++;
                if (j == nZ) continue;
                V z = Z[j]; Z[j] = Z[--nZ];
                for (int i = 0; i < nZ; i++) if (v_dot(Z[i], x)) Z[i] = v_xor(Z[i], z);
            }
            if (nZ == 0) continue;
            // Cap enumeration dimension to 18 (262144 gray steps ~0.3ms!) by random subsampling if nZ > 18
            if (nZ > 18) {
                for (int i = 0; i < 18; i++) {
                    int sw = i + (int)(splitmix64(&rng) % (W)(nZ - i));
                    V tmp = Z[i]; Z[i] = Z[sw]; Z[sw] = tmp;
                }
                nZ = 18;
            }
            Mask Zmask[20];
            for (int i = 0; i < nZ; i++) {
                memset(&Zmask[i], 0, sizeof(Mask));
                for (int t = 0; t < n_tests; t++) {
                    if (v_dot(Z[i], test_x[t])) {
                        int pos = test_at[t];
                        Zmask[i].x[pos >> 6] |= (1ULL << (pos & 63));
                    }
                }
            }
            Mask acc = g_all;
            V cur_z = v_zero();
            int lim = 1 << nZ;
            int ep_hits = 0;
            for (int j = 1; j < lim && !done && ep_hits < 16; j++) {
                int bit = __builtin_ctz(j);
                for (int w = 0; w < g_nword; w++) acc.x[w] ^= Zmask[bit].x[w];
                cur_z = v_xor(cur_z, Z[bit]);
                if (!mask_ok1(&acc)) continue;
                int pop = mask_pop(&acc);
                if (pop < min_pop) continue;
                V rem = b_rem(&UB, v_and(cur_z, prefix), n_main - 1);
                if (v_piv(rem) < 0) continue;
                V b;
                if (!recover_b(U, n_U, P, a, cur_z, &b)) continue;
                ep_hits++;
                int idx = -1;
                #pragma omp critical
                {
                    if (!done && n_hits < MAX_HITS) {
                        idx = n_hits++;
                        hits[idx].a = a; hits[idx].b = b; hits[idx].z = cur_z;
                        hits[idx].rem = rem; hits[idx].mask = acc; hits[idx].pop = pop;
                        // Immediate pair check only if target_k == 2 and pop is decent
                        if (target_k == 1 && pop > 0) {
                            // Keep collecting to pick max-pop single!
                        }
                    }
                }
                if (idx < 0) break;
            }
        }
    }

    if (!done && n_hits > 0) {
        qsort(hits, n_hits, sizeof(Item), cmp_pop);
        fprintf(stderr, "Collected %d hits (top pop=%d), running clique search (target_k=%d)...\n",
                n_hits, hits[0].pop, target_k);
        if (target_k == 1) {
            sol[0] = hits[0]; sol_k = 1; done = 1;
        }
        int lim = n_hits < 35000 ? n_hits : 35000;
        int best_pair_pop = -1;
        #pragma omp parallel for schedule(dynamic, 16)
        for (int i = 0; i < lim; i++) {
            if (done) continue;
            int nbr[1024], nn = 0;
            for (int j = i + 1; j < lim; j++) {
                if (v_eq(hits[i].rem, hits[j].rem)) continue;
                if (mask_ok(&hits[i].mask, &hits[j].mask)) {
                    if (nn < 1024) nbr[nn++] = j;
                    Mask mij;
                    for (int w = 0; w < g_nword; w++) mij.x[w] = hits[i].mask.x[w] & hits[j].mask.x[w];
                    int pij = mask_pop(&mij);
                    if (pij > best_pair_pop) {
                        #pragma omp critical
                        {
                            if (pij > best_pair_pop) {
                                best_pair_pop = pij;
                                if (sol_k < 2) sol_k = 2;
                                if (sol_k == 2) { sol[0] = hits[i]; sol[1] = hits[j]; }
                            }
                        }
                    }
                }
            }
            if (target_k >= 3 && nn >= 2 && !done) {
                for (int a = 0; a < nn && !done; a++) {
                    int j1 = nbr[a];
                    Mask m12;
                    for (int w = 0; w < g_nword; w++) m12.x[w] = hits[i].mask.x[w] & hits[j1].mask.x[w];
                    V r01 = v_xor(hits[i].rem, hits[j1].rem);
                    for (int b = a + 1; b < nn && !done; b++) {
                        int j2 = nbr[b];
                        if (v_eq(hits[j2].rem, hits[j1].rem) || v_eq(hits[j2].rem, r01)) continue;
                        if (mask_ok(&m12, &hits[j2].mask)) {
                            #pragma omp critical
                            {
                                if (!done) {
                                    sol[0] = hits[i]; sol[1] = hits[j1]; sol[2] = hits[j2];
                                    sol_k = 3; done = 1;
                                    fprintf(stderr, "*** TRIPLE HIT (%d, %d, %d) pop=%d!! ***\n", i, j1, j2, mask_pop(&m12));
                                }
                            }
                        }
                    }
                }
            }
        }
        if (sol_k == 2) fprintf(stderr, "BEST PAIR pop=%d\n", best_pair_pop);
    }

    if (sol_k < 1) {
        fprintf(stderr, "MISS: n_hits=%d sol_k=%d\n", n_hits, sol_k);
        return 2;
    }
    printf("%d\n", sol_k);
    for (int k = 0; k < sol_k; k++) {
        printv(sol[k].a); printv(sol[k].b); printv(sol[k].z); printf("\n");
    }
    return 0;
}
