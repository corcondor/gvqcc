// Pure C99 + BMI2 port of solver/tight.cpp (with patch + _pext_u64 shortlift + z.wt()<=min(40,db+22))
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <immintrin.h>

typedef uint64_t W;
typedef struct { W v[4]; } V;

static inline V v_zero(void) { V r = {{0,0,0,0}}; return r; }
static inline V v_xor(V a, V b) { V r; for (int i=0;i<4;i++) r.v[i]=a.v[i]^b.v[i]; return r; }
static inline V v_and(V a, V b) { V r; for (int i=0;i<4;i++) r.v[i]=a.v[i]&b.v[i]; return r; }
static inline int v_wt(V a) { int r=0; for (int i=0;i<4;i++) r+=__builtin_popcountll(a.v[i]); return r; }
static inline int v_bit(V a, int i) { return (int)((a.v[i>>6] >> (i&63)) & 1ULL); }
static inline int v_piv(V a) {
    for (int j=0;j<4;j++) if (a.v[j]) return (j<<6) + __builtin_ctzll(a.v[j]);
    return -1;
}

typedef struct { V x[256], rep[256]; } Basis;
static int b_add(Basis *B, V a, V b) {
    int p;
    while ((p = v_piv(a)) >= 0) {
        if (!v_bit(B->x[p], p)) { B->x[p]=a; B->rep[p]=b; return 1; }
        a = v_xor(a, B->x[p]); b = v_xor(b, B->rep[p]);
    }
    return 0;
}
static int b_outside(const Basis *B, V a) {
    int p;
    while ((p = v_piv(a)) >= 0) {
        if (!v_bit(B->x[p], p)) return 1;
        a = v_xor(a, B->x[p]);
    }
    return 0;
}

static W rng_s = 1;
static inline W rnd(void) {
    W z = (rng_s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static V ca, cb, cc, freepos, patch, patch_b, complement;
static V ka[256], kb[256], kc[256];
static int na, nb, nc, np;
static Basis prior;

static int restrict_to(V support, V *value, V *K, int *nk, V wanted) {
    Basis B; memset(&B, 0, sizeof(B));
    int n = 0;
    for (int i=0;i<*nk;i++) {
        V x = K[i], z = v_and(x, support);
        int p;
        while ((p = v_piv(z)) >= 0 && v_bit(B.x[p], p)) { z = v_xor(z, B.x[p]); x = v_xor(x, B.rep[p]); }
        if (p < 0) K[n++] = x;
        else { B.x[p]=z; B.rep[p]=x; }
    }
    *nk = n;
    V miss = v_and(support, v_xor(*value, wanted));
    int p;
    while ((p = v_piv(miss)) >= 0) {
        if (!v_bit(B.x[p], p)) return 0;
        miss = v_xor(miss, B.x[p]); *value = v_xor(*value, B.rep[p]);
    }
    return 1;
}

static int lift(V cover, V b, const V *K, int nk, V a, V c) {
    Basis B; memset(&B, 0, sizeof(B));
    for (int i=0;i<nk;i++) b_add(&B, v_and(K[i], cover), K[i]);
    V rem = v_and(cover, b);
    int p;
    while ((p = v_piv(rem)) >= 0) {
        if (!v_bit(B.x[p], p)) return 0;
        rem = v_xor(rem, B.x[p]); b = v_xor(b, B.rep[p]);
    }
    if (v_wt(v_xor(v_and(a, b), c)) != 0) return 0;
    printf("%llx %llx %llx %llx %llx %llx %llx %llx\n",
           a.v[0], a.v[1], a.v[2], a.v[3], b.v[0], b.v[1], b.v[2], b.v[3]);
    return 1;
}

static int shortlift(V cover, V b, const V *K, int nk, V a, V c) {
    unsigned shifts[4] = {0, 0, 0, 0};
    for (int j=1;j<4;j++) shifts[j] = shifts[j-1] + (unsigned)__builtin_popcountll(cover.v[j-1]);
    W piv[64]; memset(piv, 0, sizeof(piv));
    for (int i=0;i<nk;i++) {
        W z = _pext_u64(K[i].v[0], cover.v[0])
            | (_pext_u64(K[i].v[1], cover.v[1]) << shifts[1])
            | (_pext_u64(K[i].v[2], cover.v[2]) << shifts[2])
            | (_pext_u64(K[i].v[3], cover.v[3]) << shifts[3]);
        while (z) {
            int p = __builtin_ctzll(z);
            if (!piv[p]) { piv[p] = z; break; }
            z ^= piv[p];
        }
    }
    W h = _pext_u64(b.v[0], cover.v[0])
        | (_pext_u64(b.v[1], cover.v[1]) << shifts[1])
        | (_pext_u64(b.v[2], cover.v[2]) << shifts[2])
        | (_pext_u64(b.v[3], cover.v[3]) << shifts[3]);
    while (h) {
        W p = piv[__builtin_ctzll(h)];
        if (!p) return 0;
        h ^= p;
    }
    return lift(cover, b, K, nk, a, c);
}

static int match(V c) {
    V a = ca, b = cb;
    V A[256], B[256];
    int da = na, db = nb;
    memcpy(A, ka, da * sizeof(V));
    memcpy(B, kb, db * sizeof(V));
    V support = v_and(c, freepos);
    if (!restrict_to(v_xor(support, patch), &a, A, &da, c) || !restrict_to(v_xor(support,patch_b), &b, B, &db, c)) return 0;
    if (da > db) {
        V tmp[256]; memcpy(tmp, A, da*sizeof(V)); memcpy(A, B, db*sizeof(V)); memcpy(B, tmp, da*sizeof(V));
        int t=da; da=db; db=t;
        V tv=a; a=b; b=tv;
    }
    // On paired rows where the two derivatives agree, the remaining
    // constraint can be A xor B = 1. Solve its linear system on the residual
    // control coordinates before testing products on the full 8-way rows.
    V partial[256],cor[256];
    memset(cor,0,sizeof(cor)); V bv=b;
    if(v_wt(complement)){
        Basis E; memset(&E,0,sizeof(E));
        int d=0;
        for(int ii=0;ii<db;ii++){
            V r=B[ii], z=v_and(r,complement);
            int j;
            while((j=v_piv(z))>=0 && v_bit(E.x[j],j)){
                z=v_xor(z,E.x[j]);r=v_xor(r,E.rep[j]);
            }
            if(j<0)B[d++]=r;
            else{E.x[j]=z;E.rep[j]=r;}
        }
        db=d;
        for(int ii=-1;ii<da;ii++){
             V z=v_and(ii<0?v_xor(v_xor(a,b),complement):A[ii],complement);
             V r=v_zero();int j;
             while((j=v_piv(z))>=0){
                 if(!v_bit(E.x[j],j))return 0;
                 z=v_xor(z,E.x[j]);r=v_xor(r,E.rep[j]);
             }
             if(ii<0)b=v_xor(b,r);else cor[ii]=r;
        }
    }
    V dry = v_xor(support, freepos);
    int lim = da < 20 ? da : 20;
    int count = 1 << lim;
    for (int i=da-1;i>0;i--) { int j=(int)(rnd()%(W)(i+1)); V t=A[i]; A[i]=A[j]; A[j]=t; t=cor[i];cor[i]=cor[j];cor[j]=t; }
    for (int i=0;i<da;i++) if (rnd() & 1ULL) {a = v_xor(a, A[i]);b=v_xor(b,cor[i]);}
    int wcap = db + 24 < 43 ? db + 24 : 43;
    for (int i=0;i<count;i++) {
        if (i) {a = v_xor(a, A[__builtin_ctz(i)]);b=v_xor(b,cor[__builtin_ctz(i)]);}
        V z = v_and(a, dry);
        if (v_wt(z) <= wcap && shortlift(z, b, B, db, a, c)) {
            fprintf(stderr, "support=%d da=%d db=%d i=%d", v_wt(support), da, db, i);
            return 1;
        }
    }
    return 0;
}

#define HT_SZ (1 << 20)
#define HT_MSK (HT_SZ - 1)
static V ht_k[HT_SZ];
static uint8_t ht_used[HT_SZ];
static int ht_insert(V x) {
    W h = x.v[0]*0x9e3779b97f4a7c15ULL ^ x.v[1]*0xbf58476d1ce4e5b9ULL ^ x.v[2]*0x94d049bb133111ebULL ^ x.v[3]*0x2545f4914f6cdd1dULL;
    int p = (int)((h ^ (h >> 32)) & HT_MSK);
    while (ht_used[p]) {
        if (ht_k[p].v[0]==x.v[0] && ht_k[p].v[1]==x.v[1] && ht_k[p].v[2]==x.v[2] && ht_k[p].v[3]==x.v[3]) return 0;
        p = (p + 1) & HT_MSK;
    }
    ht_used[p] = 1; ht_k[p] = x; return 1;
}

typedef struct { int wt; V x; } Cand;
static Cand best[200000];
static int n_best = 0;
static int cmp_cand(const void *pa, const void *pb) { return ((const Cand *)pa)->wt - ((const Cand *)pb)->wt; }

static void read_v(V *r) {
    for (int i=0;i<4;i++) if (scanf("%llx", &r->v[i]) != 1) exit(1);
}

static inline void test_c(V x, int cap, int cap2) {
    int k = v_wt(v_and(x, freepos));
    if (k > cap || k > cap2) return;
    if (!b_outside(&prior, x)) return;
    if (!ht_insert(x)) return;
    if (n_best < 200000) { best[n_best].wt = k; best[n_best].x = x; n_best++; }
}

int main(void) {
    W seed;
    if (scanf("%d%d%d%d%llu", &na, &nb, &nc, &np, &seed) != 5) return 1;
    rng_s = seed;
    read_v(&ca); read_v(&cb); read_v(&cc); read_v(&freepos); read_v(&patch); read_v(&patch_b); read_v(&complement);
    for (int i=0;i<na;i++) read_v(&ka[i]);
    for (int i=0;i<nb;i++) read_v(&kb[i]);
    for (int i=0;i<nc;i++) read_v(&kc[i]);
    memset(&prior, 0, sizeof(prior));
    for (int i=0;i<np;i++) { V t; read_v(&t); b_add(&prior, t, v_zero()); }

    int pos[256], npos = 0;
    for (int i=0;i<256;i++) if (v_bit(freepos, i)) pos[npos++] = i;

    int rounds = np <= 74 ? 3 : 2;
    int tries = np <= 74 ? 90 : 24;
    int cap = np <= 74 ? 31 : 34;
    int cap2 = 78 - nc;
    if (nb - 5 < cap2) cap2 = nb - 5;
    if (cap2 < 28) cap2 = 28;
    V L[256];

    for (int round = 0; round < rounds; round++) {
        n_best = 0;
        for (int trial = 0; trial < tries; trial++) {
            memcpy(L, kc, nc * sizeof(V));
            V m = cc;
            for (int i=npos-1;i>0;i--) { int j=(int)(rnd()%(W)(i+1)); int t=pos[i]; pos[i]=pos[j]; pos[j]=t; }
            int i = 0;
            for (int pi=0;pi<npos;pi++) {
                int p = pos[pi];
                int j = i; while (j < nc && !v_bit(L[j], p)) j++;
                if (j == nc) continue;
                V tmp = L[i]; L[i] = L[j]; L[j] = tmp;
                if (v_bit(m, p)) m = v_xor(m, L[i]);
                for (int h=0;h<nc;h++) if (h!=i && v_bit(L[h], p)) L[h] = v_xor(L[h], L[i]);
                if (++i == nc) break;
            }
            if (i != nc) continue;
            test_c(m, cap, cap2);
            for (int a=0;a<nc;a++) {
                V m1 = v_xor(m, L[a]); test_c(m1, cap, cap2);
                for (int b=0;b<a;b++) {
                    V m2 = v_xor(m1, L[b]); test_c(m2, cap, cap2);
                    for (int c=0;c<b;c++) {
                        V m3 = v_xor(m2, L[c]); test_c(m3, cap, cap2);
                        if (np <= 74 && nc < 48) for (int d=0;d<c;d++) test_c(v_xor(m3, L[d]), cap, cap2);
                    }
                }
            }
        }
        qsort(best, n_best, sizeof(Cand), cmp_cand);
        int lim_m = n_best < 8000 ? n_best : 8000;
        for (int i=0;i<lim_m;i++) {
            if (match(best[i].x)) return 0;
        }
    }
    return 2;
}
