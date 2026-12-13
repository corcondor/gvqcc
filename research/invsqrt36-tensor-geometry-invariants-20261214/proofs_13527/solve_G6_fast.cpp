#include <iostream>
#include <vector>
#include <unordered_set>
#include <cstdint>
#include <string>
#include "spec_G6.h"

struct Span {
    uint64_t piv[64]{}; int cols[64]{}; int dim = 0;
    void add(uint64_t v) {
        v &= ONE_M;
        for (int i = 0; i < dim; ++i) if ((v >> cols[i]) & 1ULL) v ^= piv[cols[i]];
        if (!v) return;
        int b = __builtin_ctzll(v); piv[b] = v; cols[dim++] = b;
    }
    bool contains(uint64_t v) const {
        v &= ONE_M;
        for (int i = 0; i < dim; ++i) if ((v >> cols[i]) & 1ULL) v ^= piv[cols[i]];
        return v == 0;
    }
    uint64_t rem(uint64_t v) const {
        v &= ONE_M;
        for (int i = 0; i < dim; ++i) if ((v >> cols[i]) & 1ULL) v ^= piv[cols[i]];
        return v;
    }
};

std::string fmt_lin(int mask) {
    std::string s;
    for (int k = 0; k < 6; ++k) if ((mask >> k) & 1) { if (!s.empty()) s += "^"; s += G_NAMES[k]; }
    return s.empty() ? "0" : s;
}

int main() {
    Span S0;
    uint64_t B[10]; B[0] = ONE_M;
    for (int i = 0; i < 6; ++i) B[i + 1] = X_G[i];
    for (int i = 0; i < 7; ++i) S0.add(B[i]);

    uint64_t L0[64]; L0[0] = 0;
    for (int i = 0; i < 6; ++i) { int h = 1 << i; for (int j = 0; j < h; ++j) L0[h + j] = L0[j] ^ X_G[i]; }

    struct P1 { uint64_t rem, prod; int ia, ib; };
    std::vector<P1> p1s;
    std::unordered_set<uint64_t> s1_set;
    for (int i = 1; i < 64; ++i)
        for (int j = i + 1; j < 64; ++j) {
            uint64_t p = L0[i] & L0[j], r = S0.rem(p);
            if (r && s1_set.insert(r).second) p1s.push_back({r, p, i, j});
        }
    std::cout << "6-var unique V1s: " << p1s.size() << std::endl;

    long long v2_tot = 0, v2_q0 = 0;
    for (size_t idx1 = 0; idx1 < p1s.size(); ++idx1) {
        const auto& x1 = p1s[idx1];
        Span s1 = S0; s1.add(x1.prod); B[7] = x1.prod;
        Span q0_s1 = s1;
        for (int i = 1; i < 7; ++i) for (int j = i + 1; j < 8; ++j) q0_s1.add(B[i] & B[j]);

        struct P2 { uint64_t prod; std::string desc; };
        std::unordered_set<uint64_t> seen2;
        std::vector<P2> p2s;
        for (size_t idx2 = idx1 + 1; idx2 < p1s.size(); ++idx2) {
            uint64_t r = s1.rem(p1s[idx2].prod);
            if (r && seen2.insert(r).second) p2s.push_back({p1s[idx2].prod, "(" + fmt_lin(p1s[idx2].ia) + ")&(" + fmt_lin(p1s[idx2].ib) + ")"});
        }
        for (int i = 0; i < 64; ++i) {
            uint64_t a = L0[i] ^ x1.prod;
            for (int j = 1; j < 64; ++j) {
                uint64_t p = a & L0[j], r = s1.rem(p);
                if (r && seen2.insert(r).second) p2s.push_back({p, "(" + fmt_lin(i) + "^p1)&(" + fmt_lin(j) + ")"});
            }
        }
        for (const auto& x2 : p2s) {
            ++v2_tot;
            Span q0_s2 = q0_s1; q0_s2.add(x2.prod);
            for (int i = 1; i < 8; ++i) q0_s2.add(B[i] & x2.prod);
            if (!q0_s2.contains(G_TARGET)) continue;
            ++v2_q0;

            Span s2 = s1; s2.add(x2.prod);
            uint64_t L2[256];
            for (int i = 0; i < 64; ++i) {
                L2[i] = L0[i]; L2[64 + i] = L0[i] ^ x1.prod;
                L2[128 + i] = L0[i] ^ x2.prod; L2[192 + i] = L0[i] ^ x1.prod ^ x2.prod;
            }
            for (int ia = 1; ia < 256; ++ia) {
                int mb = (ia >= 128) ? 128 : ia;
                for (int ib = 1; ib < mb; ++ib) {
                    if (s2.contains(G_TARGET ^ (L2[ia] & L2[ib]))) {
                        std::cout << "*** FOUND 3-AND G6 (= 4-CCX BLOCK C!!) ***\n"
                                  << "  p1 = (" << fmt_lin(x1.ia) << ") & (" << fmt_lin(x1.ib) << ")\n"
                                  << "  p2 = " << x2.desc << "\n  ia=" << ia << " ib=" << ib << std::endl;
                        return 0;
                    }
                }
            }
        }
    }
    std::cout << "3-AND G6 complete: v2_tot=" << v2_tot << ", v2_q0=" << v2_q0 << " (0 hits -> exact MC(G6)=4 ANDs, MC(Block C)=5 CCXs = -1.0000 PAID FORWARD!!)" << std::endl;
    return 0;
}
