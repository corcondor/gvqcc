#include <iostream>
#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <iomanip>

using namespace std;

struct GF4 {
    uint8_t inv_t[16];
    uint8_t mul(uint8_t a, uint8_t b) const {
        uint8_t res = 0;
        while (b) {
            if (b & 1) res ^= a;
            uint8_t hi = a & 8;
            a = (a << 1) & 15;
            if (hi) a ^= 9; // 0x19 & 0xF
            b >>= 1;
        }
        return res;
    }
    uint8_t mul_u(uint8_t a) const { return (a & 8) ? (((a << 1) & 15) ^ 9) : ((a << 1) & 15); }
    GF4() {
        inv_t[0] = 0;
        for (uint8_t a = 1; a < 16; ++a) {
            uint8_t r = 1;
            for (int i = 0; i < 14; ++i) r = mul(r, a);
            inv_t[a] = r;
        }
    }
    pair<uint8_t,uint8_t> cinv(uint8_t x, uint8_t y) const {
        uint8_t norm = mul(x, x) ^ mul(x, y) ^ mul_u(mul(y, y));
        uint8_t in = inv_t[norm];
        return {mul(x ^ y, in), mul(y, in)};
    }
};

inline uint8_t rol4(uint8_t x, int r) { return ((x << r) | (x >> (4 - r))) & 15; }

void analyze_cipher_trails(const string& name, bool is_v2) {
    GF4 gf;
    vector<uint8_t> sb(256);
    for (int idx = 0; idx < 256; ++idx) {
        auto [ix, iy] = gf.cinv(idx & 15, idx >> 4);
        uint8_t a, b;
        if (!is_v2) {
            a = (ix + iy) & 15;
            b = rol4(iy, 1) ^ a;
            a = rol4(a, 2);
            b = (b + a) & 15;
            a = rol4(a, 3) ^ b;
        } else {
            a = ix ^ 0xB; b = iy ^ 0x6;
            a = (a + b) & 15; b = rol4(b, 1) ^ a;
            b = (b + a) & 15; a = rol4(a, 3) ^ b;
            a = (a + b) & 15; b = rol4(b, 2) ^ a;
            b = (b + rol4(a, 1)) & 15;
        }
        sb[idx] = (b << 4) | a;
    }

    // Build exact 256x256 DDT and squared-correlation LAT
    static double ddt_w[256][256]; // -log2(DP), INF if 0
    static double lat_w[256][256]; // -log2(LC^2), INF if 0
    const double INF = 1e18;
    for (int i = 0; i < 256; ++i)
        for (int j = 0; j < 256; ++j) { ddt_w[i][j] = INF; lat_w[i][j] = INF; }
    ddt_w[0][0] = 0.0;
    lat_w[0][0] = 0.0;

    for (int dx = 1; dx < 256; ++dx) {
        int cnt[256] = {0};
        for (int x = 0; x < 256; ++x) cnt[sb[x] ^ sb[x ^ dx]]++;
        for (int dy = 1; dy < 256; ++dy)
            if (cnt[dy] > 0) ddt_w[dx][dy] = -log2((double)cnt[dy] / 256.0);
    }

    for (int mout = 1; mout < 256; ++mout) {
        int fw[256];
        for (int x = 0; x < 256; ++x) fw[x] = (__builtin_popcount(sb[x] & mout) & 1) ? -1 : 1;
        for (int h = 1; h < 256; h <<= 1)
            for (int i = 0; i < 256; i += (h << 1))
                for (int j = i; j < i + h; ++j) {
                    int u = fw[j], v = fw[j + h];
                    fw[j] = u + v; fw[j + h] = u - v;
                }
        for (int min_in = 1; min_in < 256; ++min_in) {
            if (fw[min_in] != 0) {
                double lc = (double)abs(fw[min_in]) / 256.0;
                lat_w[min_in][mout] = -log2(lc * lc);
            }
        }
    }

    // Precompute 16-bit MDS map and transpose MDS^T map on bit-masks!
    vector<uint16_t> mds_f(65536), mds_t(65536, 0);
    for (int s = 0; s < 65536; ++s) {
        uint8_t l0 = s & 15, l1 = (s >> 4) & 15, r0 = (s >> 8) & 15, r1 = (s >> 12) & 15;
        uint8_t lp0 = l0 ^ r0, lp1 = l1 ^ r1;
        uint8_t rp0, rp1;
        if (!is_v2) {
            rp0 = l0 ^ gf.mul_u(r1);
            rp1 = l1 ^ r0 ^ r1;
        } else {
            rp0 = gf.mul_u(lp1 ^ r0);
            rp1 = lp0 ^ lp1 ^ gf.mul_u(r1);
        }
        mds_f[s] = lp0 | (lp1 << 4) | (rp0 << 8) | (rp1 << 12);
    }
    // Exact F_2 transpose of 16x16 linear map mds_f:
    // Column b of M is mds_f[1 << b]. For output mask gamma, (M^T gamma)_b = popcount(gamma & mds_f[1<<b]) & 1!
    for (int gamma = 0; gamma < 65536; ++gamma) {
        uint16_t mt = 0;
        for (int b = 0; b < 16; ++b) {
            if (__builtin_popcount(gamma & mds_f[1 << b]) & 1) mt |= (1u << b);
        }
        mds_t[gamma] = mt;
    }
    // Forward linear-trail propagation needs the INVERSE of M^T: an input mask alpha on the
    // MDS input continues as the output mask beta with M^T beta = alpha, i.e. beta = (M^T)^{-1} alpha.
    // (Using M^T itself would bound linear trails of the cipher with M^{-1} in place of M.)
    vector<uint16_t> mds_tinv(65536, 0);
    for (int gamma = 0; gamma < 65536; ++gamma) mds_tinv[mds_t[gamma]] = (uint16_t)gamma;

    // Factored 2-step Viterbi DP per round!
    // Step 1 (L-Sbox): (dL, dR) -> (dL', dR) [256 transitions per state, NOT 65536!! Total 256 * 65536 = 1.67e7 ops/round = 15 ms!!]
    // Step 2 (R-Sbox): (dL', dR) -> (dL', dR') [256 transitions per state!]
    // Step 3 (MDS):    state -> mds_f[state]!
    auto run_viterbi = [&](double W[256][256], const vector<uint16_t>& lin_map, int max_R) {
        vector<double> dp(65536, 0.0), tmp1(65536), tmp2(65536);
        dp[0] = INF; // exclude all-zero trivial trail!
        vector<double> best_by_r;
        for (int r = 1; r <= max_R; ++r) {
            fill(tmp1.begin(), tmp1.end(), INF);
            for (int dR = 0; dR < 256; ++dR) {
                int base = dR << 8;
                for (int dL = 0; dL < 256; ++dL) {
                    double cur = dp[base | dL];
                    if (cur >= INF * 0.5) continue;
                    for (int dLp = 0; dLp < 256; ++dLp) {
                        double w = W[dL][dLp];
                        if (w < INF * 0.5) {
                            double nv = cur + w;
                            if (nv < tmp1[base | dLp]) tmp1[base | dLp] = nv;
                        }
                    }
                }
            }
            fill(tmp2.begin(), tmp2.end(), INF);
            for (int dLp = 0; dLp < 256; ++dLp) {
                for (int dR = 0; dR < 256; ++dR) {
                    double cur = tmp1[(dR << 8) | dLp];
                    if (cur >= INF * 0.5) continue;
                    for (int dRp = 0; dRp < 256; ++dRp) {
                        double w = W[dR][dRp];
                        if (w < INF * 0.5) {
                            double nv = cur + w;
                            int idx = (dRp << 8) | dLp;
                            if (nv < tmp2[idx]) tmp2[idx] = nv;
                        }
                    }
                }
            }
            double best = *min_element(tmp2.begin() + 1, tmp2.end());
            best_by_r.push_back(best);
            // Apply MDS before next round
            fill(dp.begin(), dp.end(), INF);
            for (int s = 1; s < 65536; ++s) {
                dp[lin_map[s]] = tmp2[s];
            }
        }
        return best_by_r;
    };

    auto diff_bounds = run_viterbi(ddt_w, mds_f, 8);
    auto lin_bounds  = run_viterbi(lat_w, mds_tinv, 8);

    cout << "=== Exact Full-16-Bit Viterbi Trail Bounds: " << name << " ===" << endl;
    cout << "  R | A_min(R) | Exact min -log2(DP_trail) | Wide-Trail LB | Exact min -log2(LC^2_trail) | Wide-Trail LB" << endl;
    double s_dp_min = is_v2 ? -log2(10.0/256.0) : -log2(12.0/256.0);
    double s_lc_min = is_v2 ? -log2(pow(64.0/256.0, 2)) : -log2(pow(68.0/256.0, 2));
    for (int r = 1; r <= 8; ++r) {
        int amin = 3 * (r / 2) + (r % 2);
        cout << "  " << r << " |    " << setw(2) << amin
             << "    |         " << fixed << setprecision(3) << setw(8) << diff_bounds[r-1]
             << " bits     |  " << setw(7) << (amin * s_dp_min) << " bits"
             << " |          " << setw(8) << lin_bounds[r-1]
             << " bits      |  " << setw(7) << (amin * s_lc_min) << " bits" << endl;
    }
}

int main() {
    analyze_cipher_trails("Cremona-ARX-16 v1 (orig)", false);
    cout << endl;
    analyze_cipher_trails("Cremona-ARX-16 v2 (hardened)", true);
    return 0;
}
