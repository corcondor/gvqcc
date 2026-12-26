#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

typedef uint64_t U;
typedef unsigned __int128 W;

typedef struct { U w[4]; } V4;
typedef struct { U lo, hi; } V2;

static inline unsigned par2(V2 a, V2 b) {
    return __builtin_parityll(a.lo & b.lo) ^ __builtin_parityll(a.hi & b.hi);
}
static inline int getbit4(const V4 *v, int r) {
    return (int)((v->w[r >> 6] >> (r & 63)) & 1ULL);
}
static inline U xorshift64(U *s) {
    U x = *s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    return (*s = x);
}

static int slen, nr, nK, nOrth, nFixed, nMulti, nU126;
static V4 a10v, deltav, Kvec[96];
static V2 Orth[64], U126_piv[128];
static int U126_bit[128];

typedef struct { int r; V2 m; } FixRow;
typedef struct { int r; int cnt; V2 *ms; } MulRow;
static FixRow Fixed[256];
static MulRow Multi[256];

static int in_U126(V2 pf) {
    for (int i = 0; i < nU126; i++) {
        int b = U126_bit[i];
        int set = (b < 64) ? (int)((pf.lo >> b) & 1ULL) : (int)((pf.hi >> (b - 64)) & 1ULL);
        if (set) {
            pf.lo ^= U126_piv[i].lo;
            pf.hi ^= U126_piv[i].hi;
        }
    }
    return (pf.lo == 0 && pf.hi == 0);
}

static inline int clz128(W x) {
    U hi = (U)(x >> 64);
    if (hi) return __builtin_clzll(hi);
    return 64 + __builtin_clzll((U)x);
}
static inline unsigned par128(W x) {
    return __builtin_parityll((U)x) ^ __builtin_parityll((U)(x >> 64));
}

int main(void) {
    U seed; int tries, min_multi;
    if (scanf("%d%d%d%d%d%d%d%llu%d%d", &slen, &nr, &nK, &nOrth, &nFixed, &nMulti, &nU126, &seed, &tries, &min_multi) != 10) return 2;
    if (nK > 90 || nOrth > 64) return 3;
    for (int j = 0; j < 4; j++) if (scanf("%llx", &a10v.w[j]) != 1) return 2;
    for (int j = 0; j < 4; j++) if (scanf("%llx", &deltav.w[j]) != 1) return 2;
    for (int i = 0; i < nK; i++)
        for (int j = 0; j < 4; j++) if (scanf("%llx", &Kvec[i].w[j]) != 1) return 2;
    for (int i = 0; i < nOrth; i++)
        if (scanf("%llx%llx", &Orth[i].lo, &Orth[i].hi) != 2) return 2;
    for (int i = 0; i < nU126; i++)
        if (scanf("%d%llx%llx", &U126_bit[i], &U126_piv[i].lo, &U126_piv[i].hi) != 3) return 2;
    for (int i = 0; i < nFixed; i++)
        if (scanf("%d%llx%llx", &Fixed[i].r, &Fixed[i].m.lo, &Fixed[i].m.hi) != 3) return 2;
    for (int i = 0; i < nMulti; i++) {
        if (scanf("%d%d", &Multi[i].r, &Multi[i].cnt) != 2) return 2;
        Multi[i].ms = (V2 *)malloc(sizeof(V2) * Multi[i].cnt);
        for (int k = 0; k < Multi[i].cnt; k++)
            if (scanf("%llx%llx", &Multi[i].ms[k].lo, &Multi[i].ms[k].hi) != 2) return 2;
    }

    U ff_lo = (slen >= 64) ? ~0ULL : ((1ULL << slen) - 1ULL);
    U ff_hi = (slen > 64) ? ((slen == 128) ? ~0ULL : ((1ULL << (slen - 64)) - 1ULL)) : 0ULL;
    int nvar = nK + 2;

    int best_mk = -1, best_tk = -1, best_c1 = 0, best_c2 = 0;
    V4 best_a = {{0}}, best_b = {{0}};
    volatile int stop = 0;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        U rng = seed ^ (0x9e3779b97f4a7c15ULL * (U)(tid + 1));
        if (!rng) rng = 123456789ULL + tid;
        W piv[128];
        W nullv[128];

        #pragma omp for schedule(dynamic, 64)
        for (int tr = 0; tr < tries; tr++) {
            if (stop) continue;
            // Random a in K
            V4 a = {{0, 0, 0, 0}};
            for (int i = 0; i < nK; i += 32) {
                U bits = xorshift64(&rng);
                int lim = (i + 32 < nK) ? (i + 32) : nK;
                for (int j = i; j < lim; j++) {
                    if ((bits >> (j - i)) & 1ULL) {
                        a.w[0] ^= Kvec[j].w[0]; a.w[1] ^= Kvec[j].w[1];
                        a.w[2] ^= Kvec[j].w[2]; a.w[3] ^= Kvec[j].w[3];
                    }
                }
            }
            V2 af = { a.w[0] & ff_lo, a.w[1] & ff_hi };
            if (!af.lo && !af.hi) continue;

            memset(piv, 0, sizeof(W) * nvar);
            // Add nOrth equations
            for (int oi = 0; oi < nOrth; oi++) {
                V2 ao = { af.lo & Orth[oi].lo, af.hi & Orth[oi].hi };
                W row = 0;
                for (int i = 0; i < nK; i++) {
                    V2 kf = { Kvec[i].w[0] & ff_lo, Kvec[i].w[1] & ff_hi };
                    if (par2(ao, kf)) row |= ((W)1 << i);
                }
                while (row) {
                    int bl = 127 - clz128(row);
                    if (piv[bl]) row ^= piv[bl];
                    else { piv[bl] = row; break; }
                }
            }
            // Add nFixed equations
            for (int fi = 0; fi < nFixed; fi++) {
                int r = Fixed[fi].r;
                V2 am0 = { af.lo & Fixed[fi].m.lo, af.hi & Fixed[fi].m.hi };
                int ar = getbit4(&a, r);
                W row = 0;
                for (int i = 0; i < nK; i++) {
                    V2 kf = { Kvec[i].w[0] & ff_lo, Kvec[i].w[1] & ff_hi };
                    int bit = par2(am0, kf) ^ (ar & getbit4(&Kvec[i], r));
                    if (bit) row |= ((W)1 << i);
                }
                if (getbit4(&a10v, r)) row |= ((W)1 << nK);
                if (getbit4(&deltav, r)) row |= ((W)1 << (nK + 1));
                while (row) {
                    int bl = 127 - clz128(row);
                    if (piv[bl]) row ^= piv[bl];
                    else { piv[bl] = row; break; }
                }
            }
            int ndim = 0;
            for (int i = 0; i < nvar; i++) {
                if (!piv[i]) {
                    W w = ((W)1 << i);
                    for (int j = i + 1; j < nvar; j++) {
                        if (piv[j] && par128(piv[j] & w)) w |= ((W)1 << j);
                    }
                    nullv[ndim++] = w;
                }
            }
            if (ndim == 0) continue;

            int nsamples = (ndim <= 9) ? ((1 << ndim) - 1) : 512;
            for (int s = 1; s <= nsamples; s++) {
                if (stop) break;
                W sol = 0;
                if (ndim <= 9) {
                    for (int k = 0; k < ndim; k++) if ((s >> k) & 1) sol ^= nullv[k];
                } else {
                    U r1 = xorshift64(&rng), r2 = xorshift64(&rng);
                    for (int k = 0; k < ndim; k++) {
                        U bit = (k < 64) ? ((r1 >> k) & 1ULL) : ((r2 >> (k - 64)) & 1ULL);
                        if (bit) sol ^= nullv[k];
                    }
                    if (!sol) continue;
                }
                int c1 = (int)((sol >> nK) & 1);
                int c2 = (int)((sol >> (nK + 1)) & 1);
                V4 b = {{0, 0, 0, 0}};
                for (int i = 0; i < nK; i++) {
                    if ((sol >> i) & 1) {
                        b.w[0] ^= Kvec[i].w[0]; b.w[1] ^= Kvec[i].w[1];
                        b.w[2] ^= Kvec[i].w[2]; b.w[3] ^= Kvec[i].w[3];
                    }
                }
                V4 p;
                p.w[0] = a.w[0] & b.w[0]; p.w[1] = a.w[1] & b.w[1];
                p.w[2] = a.w[2] & b.w[2]; p.w[3] = a.w[3] & b.w[3];
                V2 pf = { p.w[0] & ff_lo, p.w[1] & ff_hi };
                if (in_U126(pf)) continue;

                int ok = 1, mk = 0, tk = 0;
                for (int mi = 0; mi < nMulti; mi++) {
                    int r = Multi[mi].r;
                    int want = getbit4(&p, r) ^ (c1 & getbit4(&a10v, r)) ^ (c2 & getbit4(&deltav, r));
                    int cnt_ok = 0;
                    V2 *ms = Multi[mi].ms;
                    int cnt = Multi[mi].cnt;
                    for (int k = 0; k < cnt; k++) {
                        if ((int)par2(pf, ms[k]) == want) cnt_ok++;
                    }
                    if (cnt_ok == 0) { ok = 0; break; }
                    if (cnt_ok > 1) mk++;
                    tk += cnt_ok;
                }
                if (ok) {
                    #pragma omp critical
                    {
                        if (mk > best_mk || (mk == best_mk && tk > best_tk)) {
                            best_mk = mk; best_tk = tk; best_c1 = c1; best_c2 = c2;
                            best_a = a; best_b = b;
                            if (best_mk >= min_multi) stop = 1;
                        }
                    }
                }
            }
        }
    }
    if (best_mk < 0) return 1;
    printf("%d %d %d %d\n", best_mk, best_tk, best_c1, best_c2);
    printf("%llx %llx %llx %llx\n", best_a.w[0], best_a.w[1], best_a.w[2], best_a.w[3]);
    printf("%llx %llx %llx %llx\n", best_b.w[0], best_b.w[1], best_b.w[2], best_b.w[3]);
    return 0;
}
