// Exact (value-preserving) savings search on an invsqrt op list: for every Toffoli-class op, over all inputs and two
// HMR coin seeds, record (1) which control combinations occur and (2) whether the value written is an affine function
// of the other wires (then the op = HMR + Clifford phase fix + CX's, 0 Toffoli).  usage: savings ops.txt
#include "qsim.h"
#include <cstdio>

struct Basis {  // incremental GF(2) elimination of rows over 40 coefficient bits + rhs
    u64 piv[64];
    bool used[64];
    bool bad;
    Basis() : bad(false) { memset(used, 0, sizeof used); }
    void add(u64 row) {  // bits 0..39 coefficients, bit 63 rhs
        if (bad) return;
        u64 c;
        while ((c = row & ~(1ULL << 63))) {
            int p = __builtin_ctzll(c);
            if (!used[p]) { used[p] = true; piv[p] = row; return; }
            row ^= piv[p];
        }
        if (row >> 63) bad = true;
    }
};

int main(int argc, char** argv) {
    auto ops = load_ops(argv[1]);
    const int n = (int)ops.size();
    int nq = 0;
    for (auto& I : ops) if (I.op == CCX_) nq = std::max(nq, std::max(I.a, std::max(I.b, I.c)) + 1);
    nq = 36;
    std::vector<int> toff;
    for (int k = 0; k < n; k++) if (ops[k].op == CCX_ || ops[k].op == CCZ_ || ops[k].op == CSWAP_) toff.push_back(k);
    const int T = (int)toff.size();
    std::vector<int> slot(n, -1);
    for (int j = 0; j < T; j++) slot[toff[j]] = j;
    std::vector<unsigned> combos(T, 0);       // bit (a | b<<1 | c<<2) seen on executing lanes
    std::vector<long long> execs(T, 0);
    std::vector<Basis> affine(T);
    const u64 nb = nbatches();
    const int threads = nthreads();
    std::mutex mu;
    std::atomic<u64> next(0);
    auto work = [&]() {
        std::vector<unsigned> lc(T, 0);
        std::vector<long long> le(T, 0);
        std::vector<Basis> lb(T);
        State s;
        u64 xs[64], lm;
        for (;;) {
            u64 b = next.fetch_add(1);
            if (b >= 2 * nb) break;
            u64 seed = 1 + (b >= nb ? 12344 : 0), bb = b % nb;
            batch_inputs(bb, xs, lm);
            init_state(s, xs);
            for (int k = 0; k < n; k++) {
                const Ins& I = ops[k];
                int j = slot[k];
                if (j >= 0) {
                    u64 m = s.cur;
                    if (I.cond >= 0) m &= s.B[I.cond];
                    m &= lm;
                    le[j] += __builtin_popcountll(m);
                    u64 va = s.Q[I.a], vb = s.Q[I.b], vc = s.Q[I.c];
                    for (int comb = 0; comb < 8; comb++) {
                        u64 w = m & ((comb & 1) ? va : ~va) & ((comb & 2) ? vb : ~vb) & ((comb & 4) ? vc : ~vc);
                        if (w) lc[j] |= 1u << comb;
                    }
                    if (I.op == CCX_ && !lb[j].bad && (bb % 7 == 0 || b < 4096)) {
                        u64 post = vc ^ (va & vb);
                        for (u64 z = m; z; z &= z - 1) {
                            int l = __builtin_ctzll(z);
                            u64 row = 0;
                            for (int q = 0; q < nq; q++) if (q != I.c) row |= ((s.Q[q] >> l) & 1ULL) << q;
                            row |= 1ULL << 39;  // constant term
                            row |= ((post >> l) & 1ULL) << 63;
                            lb[j].add(row);
                        }
                    }
                }
                step(s, I, coin_word(seed, bb, k), lm);
            }
        }
        std::lock_guard<std::mutex> g(mu);
        for (int j = 0; j < T; j++) {
            combos[j] |= lc[j];
            execs[j] += le[j];
            if (lb[j].bad) affine[j].bad = true;
            for (int p = 0; p < 64; p++) if (lb[j].used[p]) affine[j].add(lb[j].piv[p]);
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < threads; t++) th.emplace_back(work);
    for (auto& t : th) t.join();
    int c_dead = 0, c_comb = 0, c_aff = 0;
    double paid = 0;
    for (int j = 0; j < T; j++) {
        const Ins& I = ops[toff[j]];
        double per = (double)execs[j] / (2.0 * NINPUT);
        const char* why = nullptr;
        if (execs[j] == 0) { why = "never-executed"; c_dead++; }
        else if (I.op == CCX_) {
            unsigned ab = 0;
            for (int comb = 0; comb < 8; comb++) if (combos[j] >> comb & 1) ab |= 1u << (comb & 3);
            if (__builtin_popcount(ab) < 4) { why = "controls-miss-a-combination"; c_comb++; }
            else if (!affine[j].bad) { why = "output-affine(sample)"; c_aff++; }
        } else if (I.op == CCZ_) {
            if (__builtin_popcount(combos[j]) < 8) { why = "ccz-misses-a-combination"; c_comb++; }
        } else if (I.op == CSWAP_) {
            bool ctl1 = false, differ = false;
            for (int comb = 0; comb < 8; comb++) if (combos[j] >> comb & 1) {
                if (comb & 1) { ctl1 = true; if (((comb >> 1) & 1) != ((comb >> 2) & 1)) differ = true; }
            }
            bool ctl0 = false;
            for (int comb = 0; comb < 8; comb++) if ((combos[j] >> comb & 1) && !(comb & 1)) ctl0 = true;
            if (!ctl1 || !differ) { why = "cswap-noop"; c_comb++; }
            else if (!ctl0) { why = "cswap-control-always-1"; c_comb++; }
        }
        if (why) {
            printf("CAND op %d type %d a %d b %d c %d cond %d paid %.4f combos 0x%02x %s\n", toff[j], I.op, I.a, I.b, I.c,
                   I.cond, per, combos[j], why);
            paid += per;
        }
    }
    printf("toffoli-class ops %d; never %d, missing-combination %d, affine-output %d; paid in candidates %.4f\n", T,
           c_dead, c_comb, c_aff, paid);
}
