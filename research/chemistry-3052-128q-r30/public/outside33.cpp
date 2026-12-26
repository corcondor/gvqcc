// Chemistry R33. C++17. Enumerate signatures on 58 pairs and bound the rank
// forced on the other 36. No angle table is embedded here.
// Input in order, whitespace-separated unsigned integers:
//  2, dimension of inner quotient (27 or 28)
//  36 pairs of quotient columns, bit-packed
//  58 pairs of outer columns modulo L (34 bits)
//  For each of 116 unit signatures, two 36-bit inner evaluation masks and
//  its two-bit consistency syndrome, obtained by Gaussian elimination.
//  Four pairs of masks from the kernel of the restriction to the outside.
// Output: w = candidate needing a full rank check, c = totals by outer weight.
// Weight 6 is used only to bound the rank. Its signatures are not enumerated.
#include <algorithm>
#include <cassert>
#include <cstdio>
using W = unsigned long long;
struct Image { W a, b, check; };
Image image[58][4], kernel[4];
W inner[36][2], outer[58][2], min_support[7];
W tried[7], consistent[7], survive[7];
int dim, min_rank[7];

struct Basis {
    W pivot[64] = {};
    int rank = 0;
    void add(W x) {
        while (x) {
            int k = __builtin_ctzll(x);
            if (!pivot[k]) { pivot[k] = x; ++rank; return; }
            x ^= pivot[k];
        }
    }
};

void subsets(int left, int start, int k, const Basis &b) {
    if (!left) { min_rank[k] = std::min(min_rank[k], b.rank); return; }
    for (int i = start; i <= 58 - left; ++i) {
        Basis c = b;
        c.add(outer[i][0]);
        c.add(outer[i][1]);
        subsets(left - 1, i + 1, k, c);
    }
}

void support_bound() {
    W c[32][2] = {}, hist[37] = {}, a = 0, b = 0;
    for (int i = 0; i < 36; ++i)
        for (int j = 0; j < 2; ++j)
            for (int t = 0; t < dim; ++t)
                c[t][j] |= ((inner[i][j] >> t) & 1) << i;
    for (W i = 1; i < (1ULL << dim); ++i) {
        int u = __builtin_ctzll(i);
        a ^= c[u][0]; b ^= c[u][1];
        ++hist[__builtin_popcountll(a | b)];
    }
    assert(!hist[0]);
    for (int k = 1; k <= 6; ++k) {
        int d = min_rank[k];
        assert(0 < d && d <= dim);
        W rem = (1ULL << d) - 1;
        W per_pair = std::min(rem, 3ULL * (1ULL << d) / 4);
        W total = 0;
        for (int w = 1; w <= 36; ++w) {
            W take = std::min(hist[w], rem);
            total += take * w; rem -= take;
        }
        assert(!rem);
        min_support[k] = (total + per_pair - 1) / per_pair;
        printf("bound %d %llu\n", k, min_support[k]);
    }
}

void test(int k, W u, W v, Image z) {
    ++tried[k];
    if (z.check) return;
    ++consistent[k];
    for (const auto &h : kernel) {
        W y = (z.a ^ h.a) | (z.b ^ h.b);
        if (__builtin_popcountll(y) > int(36 - min_support[k])) continue;
        Basis b;
        int limit = dim - min_rank[k];
        for (W w = y; w && b.rank <= limit; w &= w - 1) {
            int j = __builtin_ctzll(w);
            b.add(inner[j][0]); b.add(inner[j][1]);
        }
        if (b.rank <= limit) {
            ++survive[k];
            printf("w %d %llu %llu %llu %d\n", k, u, v, y, b.rank);
        }
    }
}

template<int D> void dfs(int start, int k, W u, W v, Image z) {
    if constexpr (D == 0) test(k, u, v, z);
    else for (int i = start; i <= 58 - D; ++i) {
        for (int t = 1; t < 4; ++t) {
            auto g = image[i][t];
            dfs<D-1>(i + 1, k, u | (W(t & 1) << i), v | (W(t >> 1) << i),
                     {z.a ^ g.a, z.b ^ g.b, z.check ^ g.check});
        }
    }
}
int main() {
    int nullity;
    if (scanf("%d%d", &nullity, &dim) != 2 || nullity != 2 || (dim != 27 && dim != 28)) return 1;
    for (auto &x : inner) if (scanf("%llu%llu", &x[0], &x[1]) != 2) return 1;
    for (auto &x : outer) if (scanf("%llu%llu", &x[0], &x[1]) != 2) return 1;
    for (auto &g : image) {
        for (int j = 1; j <= 2; ++j)
            if (scanf("%llu%llu%llu", &g[j].a, &g[j].b, &g[j].check) != 3) return 1;
        g[3] = {g[1].a ^ g[2].a, g[1].b ^ g[2].b, g[1].check ^ g[2].check};
    }
    for (auto &h : kernel) if (scanf("%llu%llu", &h.a, &h.b) != 2) return 1;
    for (int k = 1; k <= 6; ++k) { min_rank[k] = 99; subsets(k, 0, k, Basis{}); }
    support_bound();
    dfs<1>(0, 1, 0, 0, {}); dfs<2>(0, 2, 0, 0, {}); dfs<3>(0, 3, 0, 0, {});
    dfs<4>(0, 4, 0, 0, {}); dfs<5>(0, 5, 0, 0, {});
    for (int i = 1; i <= 6; ++i)
        printf("c %d %d %llu %llu %llu\n", i, min_rank[i], tried[i], consistent[i], survive[i]);
}
