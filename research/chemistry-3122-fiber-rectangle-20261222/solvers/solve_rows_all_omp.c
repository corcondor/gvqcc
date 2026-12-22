#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <omp.h>

typedef struct { uint64_t lo, hi; } u128;

static int n_free, n_m23, n_tail, n_rows;
static int m23_tw[32];
static u128 m23_u[32], m23_v[32];
static u128 tail_u[140], tail_v[140];
static uint32_t tail_out[140];
static uint32_t L24[128];
static u128 fm[40];

static int m23_u_idx[32][128], m23_u_len[32];
static int m23_v_idx[32][128], m23_v_len[32];
static int tail_u_idx[140][128], tail_u_len[140];
static int tail_v_idx[140][128], tail_v_len[140];
static int active_wires[128], n_active = 0;

static void unpack_u128(u128 m, int *arr, int *len) {
    int k = 0;
    for (int i = 0; i < 64; i++) if ((m.lo >> i) & 1) arr[k++] = i;
    for (int i = 0; i < 64; i++) if ((m.hi >> i) & 1) arr[k++] = 64 + i;
    *len = k;
}

static inline void eval64(uint64_t *w, uint32_t D24, uint64_t out_bits[24]) {
    for (int i = 0; i < n_m23; i++) {
        uint64_t a = 0, b = 0;
        int ul = m23_u_len[i], *ui = m23_u_idx[i];
        for (int j = 0; j < ul; j++) a ^= w[ui[j]];
        int vl = m23_v_len[i], *vi = m23_v_idx[i];
        for (int j = 0; j < vl; j++) b ^= w[vi[j]];
        w[m23_tw[i]] = a & b;
    }
    for (int b = 0; b < 24; b++) out_bits[b] = ((D24 >> b) & 1) ? ~0ULL : 0ULL;
    for (int k = 0; k < n_active; k++) {
        int wi = active_wires[k];
        uint64_t wv = w[wi];
        uint32_t lv = L24[wi];
        while (lv) {
            int b = __builtin_ctz(lv);
            out_bits[b] ^= wv;
            lv &= lv - 1;
        }
    }
    for (int i = 0; i < n_tail; i++) {
        uint64_t a = 0, b = 0;
        int ul = tail_u_len[i], *ui = tail_u_idx[i];
        for (int j = 0; j < ul; j++) a ^= w[ui[j]];
        int vl = tail_v_len[i], *vi = tail_v_idx[i];
        for (int j = 0; j < vl; j++) b ^= w[vi[j]];
        uint64_t p = a & b;
        uint32_t ov = tail_out[i];
        while (ov) {
            int bit = __builtin_ctz(ov);
            out_bits[bit] ^= p;
            ov &= ov - 1;
        }
    }
}

int main(void) {
    if (scanf("%d %d %d %d", &n_free, &n_m23, &n_tail, &n_rows) != 4) return 1;
    for (int i = 0; i < n_m23; i++) {
        scanf("%d %llx %llx %llx %llx", &m23_tw[i], &m23_u[i].lo, &m23_u[i].hi, &m23_v[i].lo, &m23_v[i].hi);
        unpack_u128(m23_u[i], m23_u_idx[i], &m23_u_len[i]);
        unpack_u128(m23_v[i], m23_v_idx[i], &m23_v_len[i]);
    }
    for (int i = 0; i < n_tail; i++) {
        scanf("%llx %llx %llx %llx %x", &tail_u[i].lo, &tail_u[i].hi, &tail_v[i].lo, &tail_v[i].hi, &tail_out[i]);
        unpack_u128(tail_u[i], tail_u_idx[i], &tail_u_len[i]);
        unpack_u128(tail_v[i], tail_v_idx[i], &tail_v_len[i]);
    }
    for (int w = 0; w < 128; w++) {
        scanf("%x", &L24[w]);
        if (L24[w]) active_wires[n_active++] = w;
    }
    for (int f = 0; f < n_free; f++) scanf("%llx %llx", &fm[f].lo, &fm[f].hi);

    int fm_idx[40][128], fm_len[40];
    for (int f = 0; f < n_free; f++) unpack_u128(fm[f], fm_idx[f], &fm_len[f]);

    uint64_t lane_pat[6] = {
        0xAAAAAAAAAAAAAAAAULL,
        0xCCCCCCCCCCCCCCCCULL,
        0xF0F0F0F0F0F0F0F0ULL,
        0xFF00FF00FF00FF00ULL,
        0xFFFF0000FFFF0000ULL,
        0xFFFFFFFF00000000ULL
    };

    int n_hi_bits = n_free - 6;
    uint64_t n_blocks = 1ULL << n_hi_bits;

    for (int r = 0; r < n_rows; r++) {
        int y; u128 st; uint32_t D24;
        scanf("%d %llx %llx %x", &y, &st.lo, &st.hi, &D24);
        uint64_t sols[256];
        int nsol = 0;

        #pragma omp parallel
        {
            uint64_t base_w[128];
            for (int i = 0; i < 64; i++) base_w[i] = ((st.lo >> i) & 1) ? ~0ULL : 0ULL;
            for (int i = 0; i < 64; i++) base_w[64+i] = ((st.hi >> i) & 1) ? ~0ULL : 0ULL;
            for (int f = 0; f < 6 && f < n_free; f++) {
                for (int j = 0; j < fm_len[f]; j++) base_w[fm_idx[f][j]] ^= lane_pat[f];
            }
            uint64_t w[128], out_bits[24];
            #pragma omp for schedule(dynamic, 1024)
            for (uint64_t blk = 0; blk < n_blocks; blk++) {
                for (int i = 0; i < 128; i++) w[i] = base_w[i];
                for (int b = 0; b < n_hi_bits; b++) {
                    if ((blk >> b) & 1) {
                        int f = 6 + b;
                        for (int j = 0; j < fm_len[f]; j++) w[fm_idx[f][j]] ^= ~0ULL;
                    }
                }
                eval64(w, D24, out_bits);
                uint64_t any_err = 0;
                for (int b = 0; b < 24; b++) any_err |= out_bits[b];
                uint64_t zero_lanes = ~any_err;
                while (zero_lanes) {
                    int lane = __builtin_ctzll(zero_lanes);
                    uint64_t x = (blk << 6) | (uint64_t)lane;
                    zero_lanes &= zero_lanes - 1;
                    #pragma omp critical
                    {
                        if (nsol < 256) sols[nsol++] = x;
                    }
                }
            }
        }
        printf("%d %d", y, nsol);
        for (int i = 0; i < nsol; i++) printf(" %llx", (unsigned long long)sols[i]);
        printf("\n");
        fflush(stdout);
    }
    return 0;
}
