// Try every single affine substitution of every Toffoli-class op on a fixed sample: keep those whose data (inputs,
// scratch) stay exact; report whether the phase also stays within tolerance (no refit) or only data is clean.
// Run with CWD holding target.bin and tol.bin.  usage: subsearch ops.txt
#include "qsim.h"
#include <cmath>

int main(int argc, char** argv) {
    auto ops = load_ops(argv[1]);
    const int n = (int)ops.size();
    std::vector<u64> tgt(NINPUT), tol(NINPUT);
    { FILE* f = fopen("target.bin", "rb"); fread(tgt.data(), 8, NINPUT, f); fclose(f);
      f = fopen("tol.bin", "rb"); fread(tol.data(), 8, NINPUT, f); fclose(f); }
    // sample: 96 words = 6144 inputs: small x, powers of two/four neighbourhoods, tight-margin x, random
    std::vector<u64> xs;
    for (u64 x = 1; x <= 512; x++) xs.push_back(x);
    for (int k = 9; k < 22; k++) for (int d = -8; d <= 8; d++) { u64 x = (1ULL << k) + d; if (x >= 1 && x <= NINPUT) xs.push_back(x); }
    for (u64 d = 0; d < 64; d++) { xs.push_back(NINPUT - d); xs.push_back(166609 > d ? 166609 - d : 1); xs.push_back(1395 + d); }
    u64 r = 88172645463325252ULL;
    while (xs.size() < 6144) { r ^= r << 13; r ^= r >> 7; r ^= r << 17; xs.push_back(1 + r % NINPUT); }
    xs.resize(6144);
    const int W = 96;
    std::vector<int> toff;
    for (int k = 0; k < n; k++) if (ops[k].op == CCX_ || ops[k].op == CCZ_ || ops[k].op == CSWAP_) toff.push_back(k);
    std::vector<std::pair<int, int>> cand;
    for (int k : toff) { int nc = ops[k].op == CSWAP_ ? 2 : 8; for (int c = 0; c < nc; c++) cand.push_back({k, c}); }
    std::atomic<size_t> next(0);
    std::mutex mu;
    std::vector<std::string> found;
    std::atomic<long long> data_clean(0);
    auto work = [&]() {
        std::vector<State> st(1);
        State s;
        for (;;) {
            size_t i = next.fetch_add(1);
            if (i >= cand.size()) break;
            int ks = cand[i].first, code = cand[i].second;
            bool data_ok = true, phase_ok = true;
            long long worst_over = 0;
            for (int w = 0; w < W && data_ok; w++) {
                u64 x64[64];
                for (int l = 0; l < 64; l++) x64[l] = xs[w * 64 + l];
                init_state(s, x64);
                u64 in[22];
                for (int q = 0; q < 22; q++) in[q] = s.Q[q];
                for (int k = 0; k < n; k++) {
                    const Ins& I = ops[k];
                    if (k == ks) {
                        u64 m = s.cur;
                        if (I.cond >= 0) m &= s.B[I.cond];
                        u64 f = 0;
                        if (code & 1) f ^= s.Q[I.a];
                        if (code & 2) f ^= s.Q[I.b];
                        if (code & 4) f ^= ~0ULL;
                        if (I.op == CCX_) s.Q[I.c] ^= f & m;
                        else if (I.op == CCZ_) s.sign ^= f & s.Q[I.c] & m;
                        else if (code & 1) { u64 d = (s.Q[I.b] ^ s.Q[I.c]) & m; s.Q[I.b] ^= d; s.Q[I.c] ^= d; }
                        continue;
                    }
                    step(s, I, coin_word(1, w, k), ~0ULL);
                }
                for (int q = 0; q < 36; q++) if (s.Q[q] != (q < 22 ? in[q] : 0)) { data_ok = false; break; }
                if (!data_ok) break;
                for (int l = 0; l < 64; l++) {
                    u64 x = x64[l];
                    u64 ph = s.rot[l] + (((s.sign >> l) & 1ULL) << 63);
                    int64_t e = (int64_t)(ph - tgt[x - 1]);
                    long long over = (e < 0 ? -e : e) - (long long)tol[x - 1];
                    if (over > 0) { phase_ok = false; worst_over = std::max(worst_over, over); }
                }
            }
            if (data_ok) {
                data_clean++;
                char buf[200];
                snprintf(buf, sizeof buf, "op %d type %d code %d cond %d phase_ok %d worst_over %lld", ks, ops[ks].op, code,
                         ops[ks].cond, phase_ok ? 1 : 0, worst_over);
                std::lock_guard<std::mutex> g(mu);
                found.push_back(buf);
            }
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < nthreads(); t++) th.emplace_back(work);
    for (auto& t : th) t.join();
    for (auto& f : found) puts(f.c_str());
    printf("candidates %zu, data-clean on the sample %lld\n", cand.size(), (long long)data_clean);
}
