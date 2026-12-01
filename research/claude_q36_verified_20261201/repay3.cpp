// Multi-cut deferred repayment.  Candidates: delete a conditional block [s,e) or substitute one Toffoli (op, code).
// Keep only data-clean candidates with unchanged rotations; then express the sign error e as a GF(2) combination of
// features taken at MANY cuts: q_i(t) and q_i(t) masked by the executing lanes M of the replaced code, plus
// quadratic terms at a few cuts.  A found solution is re-checked on a second, independent sample.
// usage: repay3 ops.txt cands.txt   (CWD: target.bin tol.bin).  cands: "DEL s e" or "SUB op code".
#include "qsim.h"
#include <string>
#include <cmath>

typedef std::vector<u64> Vec;
static const int W = 256;  // 16384 lanes

struct Cand { int type, a, b; };

struct Sim {
    std::vector<u64> xs;
    std::vector<u64> ref_sign;
    std::vector<std::vector<u64>> ref_rot;
};

static void apply_sub(State& s, const Ins& I, int code, u64 m) {
    u64 f = 0;
    if (code & 1) f ^= s.Q[I.a];
    if (code & 2) f ^= s.Q[I.b];
    if (code & 4) f ^= ~0ULL;
    if (I.op == CCX_) s.Q[I.c] ^= f & m;
    else if (I.op == CCZ_) s.sign ^= f & s.Q[I.c] & m;
    else if (code & 1) { u64 d = (s.Q[I.b] ^ s.Q[I.c]) & m; s.Q[I.b] ^= d; s.Q[I.c] ^= d; }
}

int main(int argc, char** argv) {
    auto ops = load_ops(argv[1]);
    const int n = (int)ops.size();
    std::vector<std::vector<int>> stackbits(n);
    {
        std::vector<int> st;
        for (int k = 0; k < n; k++) {
            stackbits[k] = st;
            if (ops[k].op == PUSH_) st.push_back(ops[k].cond);
            else if (ops[k].op == POP_) st.pop_back();
        }
    }
    std::vector<Cand> cands;
    {
        FILE* f = fopen(argv[2], "r");
        char t[8];
        int a, b;
        while (fscanf(f, "%7s %d %d", t, &a, &b) == 3) cands.push_back({t[0] == 'D' ? 0 : 1, a, b});
        fclose(f);
    }
    auto make_sim = [&](u64 salt) {
        Sim S;
        u64 r = 0x9E3779B97F4A7C15ULL ^ salt;
        for (int i = 0; i < 64 * W; i++) {
            r ^= r << 13; r ^= r >> 7; r ^= r << 17;
            u64 x = 1 + r % NINPUT;
            if (i < 1024) x = 1 + (u64)i * (salt & 1 ? 1 : 3);
            S.xs.push_back(x);
        }
        S.ref_sign.assign(W, 0);
        S.ref_rot.assign(W, std::vector<u64>(64));
        for (int w = 0; w < W; w++) {
            State s;
            init_state(s, &S.xs[w * 64]);
            for (int k = 0; k < n; k++) step(s, ops[k], coin_word(salt, w, k), ~0ULL);
            S.ref_sign[w] = s.sign;
            for (int l = 0; l < 64; l++) S.ref_rot[w][l] = s.rot[l];
        }
        return S;
    };
    Sim A = make_sim(1), B = make_sim(2);

    // run a candidate: returns false if data or rotations change; fills e, M and wire snapshots at cuts
    auto run = [&](const Sim& S, u64 salt, const Cand& c, const std::vector<int>& cuts, Vec& e, Vec& M,
                   std::vector<Vec>& snap) -> bool {
        e.assign(W, 0);
        M.assign(W, 0);
        snap.assign(cuts.size() * 36, Vec());
        for (auto& v : snap) v.assign(W, 0);
        const int ks = c.a;
        for (int w = 0; w < W; w++) {
            State s;
            init_state(s, &S.xs[w * 64]);
            u64 in[22];
            for (int q = 0; q < 22; q++) in[q] = s.Q[q];
            size_t nc = 0;
            for (int k = 0; k < n; k++) {
                while (nc < cuts.size() && cuts[nc] == k) {
                    for (int q = 0; q < 36; q++) snap[nc * 36 + q][w] = s.Q[q];
                    nc++;
                }
                if (k == ks) {
                    u64 m = s.cur;
                    if (ops[k].cond >= 0) m &= s.B[ops[k].cond];
                    M[w] = m;
                }
                if (c.type == 0 && k >= c.a && k < c.b) {
                    // deleted block: keep only scope bookkeeping
                    if (ops[k].op == PUSH_ || ops[k].op == POP_) step(s, ops[k], 0, ~0ULL);
                    continue;
                }
                if (c.type == 1 && k == c.a) {
                    u64 m = s.cur;
                    if (ops[k].cond >= 0) m &= s.B[ops[k].cond];
                    apply_sub(s, ops[k], c.b, m);
                    continue;
                }
                step(s, ops[k], coin_word(salt, w, k), ~0ULL);
            }
            for (int q = 0; q < 36; q++) if (s.Q[q] != (q < 22 ? in[q] : 0)) return false;
            for (int l = 0; l < 64; l++) if (s.rot[l] != S.ref_rot[w][l]) return false;
            e[w] = s.sign ^ S.ref_sign[w];
        }
        return true;
    };

    std::atomic<size_t> next(0);
    std::mutex mu;
    std::atomic<int> clean(0), exact(0), found(0);
    auto work = [&]() {
        std::vector<Vec> snap, snapB;
        Vec e, M, eB, MB;
        for (;;) {
            size_t ci = next.fetch_add(1);
            if (ci >= cands.size()) break;
            Cand c = cands[ci];
            const int ks = c.a;
            std::vector<int> bits = stackbits[ks];
            if (ops[ks].cond >= 0) bits.push_back(ops[ks].cond);
            int lo = 0, hi = n - 1;
            for (int bit : bits)
                for (int k = 0; k < n; k++)
                    if ((ops[k].op == HMR_ && ops[k].b == bit) || ((ops[k].op == BINV_ || ops[k].op == BST0_ || ops[k].op == BST1_) && ops[k].a == bit)) {
                        if (k < ks) lo = std::max(lo, k + 1);
                        else hi = std::min(hi, k);
                    }
            std::vector<int> cuts;
            for (int t = lo; t <= std::min(hi, ks + 4000); t += 29) cuts.push_back(t);
            for (int d : {0, 1, 2, 4, 8, 16, 32}) if (ks + d <= hi) cuts.push_back(ks + d);
            for (int t = std::min(hi, ks + 4000); t <= hi; t += 700) cuts.push_back(t);
            std::sort(cuts.begin(), cuts.end());
            cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
            std::sort(cuts.begin(), cuts.end(), [&](int x, int y) { return std::abs(x - ks) < std::abs(y - ks); });
            std::vector<int> sorted_cuts = cuts;
            std::sort(sorted_cuts.begin(), sorted_cuts.end());
            if (!run(A, 1, c, sorted_cuts, e, M, snap)) continue;
            clean++;
            bool zero = true;
            for (int w = 0; w < W; w++) if (e[w]) { zero = false; break; }
            if (zero) {
                exact++;
                std::lock_guard<std::mutex> g(mu);
                printf("EXACT %s %d %d\n", c.type ? "SUB" : "DEL", c.a, c.b);
                fflush(stdout);
                continue;
            }
            // feature list: (cut index, q or -1 for the mask itself, second q or -1)
            struct F { int cut, q, p; };
            std::vector<F> feats;
            std::vector<int> order;  // indices into sorted_cuts in distance order
            for (int t : cuts) order.push_back(std::lower_bound(sorted_cuts.begin(), sorted_cuts.end(), t) - sorted_cuts.begin());
            std::vector<Vec> basis;
            std::vector<int> piv;
            std::vector<std::vector<u64>> comb;
            const int MAXF = 6000;
            Vec et = e;
            std::vector<u64> ec((MAXF + 63) / 64, 0);
            size_t reduced_upto = 0;
            auto add = [&](const Vec& v0, F f) {
                if ((int)feats.size() >= MAXF) return;
                Vec v = v0;
                std::vector<u64> cm((MAXF + 63) / 64, 0);
                int id = (int)feats.size();
                feats.push_back(f);
                cm[id >> 6] |= 1ULL << (id & 63);
                for (size_t i = 0; i < basis.size(); i++) {
                    int p = piv[i];
                    if (v[p >> 6] >> (p & 63) & 1) {
                        const u64* br = basis[i].data();
                        for (int k = 0; k < W; k++) v[k] ^= br[k];
                        const u64* bc = comb[i].data();
                        for (size_t k = 0; k < cm.size(); k++) cm[k] ^= bc[k];
                    }
                }
                for (int k = 0; k < W; k++)
                    if (v[k]) {
                        piv.push_back(k * 64 + __builtin_ctzll(v[k]));
                        basis.push_back(v);
                        comb.push_back(cm);
                        return;
                    }
            };
            auto solved = [&]() {
                for (; reduced_upto < basis.size(); reduced_upto++) {
                    int p = piv[reduced_upto];
                    if (et[p >> 6] >> (p & 63) & 1) {
                        for (int k = 0; k < W; k++) et[k] ^= basis[reduced_upto][k];
                        for (size_t k = 0; k < ec.size(); k++) ec[k] ^= comb[reduced_upto][k];
                    }
                }
                for (int k = 0; k < W; k++) if (et[k]) return false;
                return true;
            };
            bool done = false;
            auto masked_vec = [&](int ci2, int q, int p) {
                Vec v(W);
                const bool m = (ci2 >> 20) & 1;
                const int cidx = ci2 & 0xfffff;
                for (int w = 0; w < W; w++) {
                    u64 val = ~0ULL;
                    if (q >= 0) val &= snap[cidx * 36 + q][w];
                    if (p >= 0) val &= snap[cidx * 36 + p][w];
                    if (m) val &= M[w];
                    v[w] = val;
                }
                return v;
            };
            // linear features, cut by cut (nearest first); masked only where the condition bits are final
            for (size_t oi = 0; oi < order.size() && !done; oi++) {
                int cidx = order[oi];
                int t = sorted_cuts[cidx];
                for (int mflag = 1; mflag >= 0; mflag--) {
                    if (mflag && !(t >= lo && t <= hi)) continue;
                    for (int q = -1; q < 36; q++) {
                        F f{cidx | (mflag << 20), q, -1};
                        add(masked_vec(f.cut, q, -1), f);
                    }
                    if (solved()) { done = true; break; }
                }
                if (oi >= 40 && !done && (int)feats.size() > 3000) break;
            }
            // quadratic features at the nearest few cuts
            for (size_t oi = 0; oi < order.size() && oi < 4 && !done; oi++) {
                int cidx = order[oi];
                int t = sorted_cuts[cidx];
                int mflag = (t >= lo && t <= hi) ? 1 : 0;
                for (int q = 0; q < 36 && (int)feats.size() < MAXF; q++)
                    for (int p = q + 1; p < 36; p++) {
                        F f{cidx | (mflag << 20), q, p};
                        add(masked_vec(f.cut, q, p), f);
                    }
                if (solved()) done = true;
            }
            if (!done) continue;
            // collect the used features and re-check on sample B
            std::vector<F> used;
            for (size_t i = 0; i < feats.size(); i++) if (ec[i >> 6] >> (i & 63) & 1) used.push_back(feats[i]);
            if (used.size() > 80) continue;
            if (!run(B, 2, c, sorted_cuts, eB, MB, snapB)) continue;
            Vec sum(W, 0);
            for (const F& f : used) {
                const bool m = (f.cut >> 20) & 1;
                const int cidx = f.cut & 0xfffff;
                for (int w = 0; w < W; w++) {
                    u64 val = ~0ULL;
                    if (f.q >= 0) val &= snapB[cidx * 36 + f.q][w];
                    if (f.p >= 0) val &= snapB[cidx * 36 + f.p][w];
                    if (m) val &= MB[w];
                    sum[w] ^= val;
                }
            }
            bool ok = true;
            for (int w = 0; w < W; w++) if (sum[w] != eB[w]) { ok = false; break; }
            if (!ok) continue;
            found++;
            std::string d;
            for (const F& f : used) {
                int cidx = f.cut & 0xfffff;
                d += " " + std::to_string(sorted_cuts[cidx]) + "/" + std::to_string((f.cut >> 20) & 1) + "/" +
                     (f.q < 0 ? std::string("1") : "q" + std::to_string(f.q)) + (f.p >= 0 ? "*q" + std::to_string(f.p) : "");
            }
            std::lock_guard<std::mutex> g(mu);
            printf("REPAY %s %d %d terms %zu :%s\n", c.type ? "SUB" : "DEL", c.a, c.b, used.size(), d.c_str());
            fflush(stdout);
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < nthreads(); t++) th.emplace_back(work);
    for (auto& t : th) t.join();
    printf("candidates %zu, data-clean %d, exact %d, repaid %d\n", cands.size(), (int)clean, (int)exact, (int)found);
}
