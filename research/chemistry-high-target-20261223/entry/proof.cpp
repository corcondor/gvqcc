// Decide whether ANY 12 of 23 row groups are consistent over GF(2).
// Each group contributes 24 equations in 2*121+24 variables.
// Columns 1..266 are coefficients, bit 0 is the right-hand side.
#include <array>
#include <cinttypes>
#include <cstdio>

namespace {
constexpr int groups = 23, required = 12, dimension = 24;
constexpr int variables = 2 * 121 + dimension;
using Row = std::array<uint64_t, (variables + 64) / 64>;
Row rows[groups][dimension], pivots[variables + 1];
int visited = 0, passing = 0, example = 0;

// Record the changed pivots to restore the parent state after recursion.
bool extend(int y, int *changed, int &count) {
    for (Row r : rows[y]) {
        bool added = false;
        for (int j = int(r.size()) - 1; j >= 0 && !added; --j) {
            while (r[j]) {
                int p = 64*j + 63 - __builtin_clzll(r[j]);
                if (p == 0) return false;
                if (!pivots[p][j]) {
                    pivots[p] = r;
                    changed[count++] = p;
                    added = true;
                    break;
                }
                for (int i = 0; i <= j; ++i) r[i] ^= pivots[p][i];
            }
        }
    }
    return true;
}

void search(int first, int depth, int mask) {
    for (int y = first; y <= groups - (required - depth); ++y) {
        int changed[dimension], count = 0;
        bool ok = extend(y, changed, count);
        int child = mask | (1 << y);
        if (depth + 1 == required) {
            ++visited;
            if (ok) { ++passing; example = child; }
        } else if (ok) {
            search(y + 1, depth + 1, child);
        }
        // A zero leading word marks an unused pivot.
        for (int i = 0; i < count; ++i) {
            int p = changed[i];
            pivots[p][p / 64] = 0;
        }
    }
}
}

int main() {
    for (auto &group : rows) {
        for (auto &r : group) {
            for (auto &x : r) if (std::scanf("%" SCNx64, &x) != 1) return 2;
            if (r.back() >> ((variables + 1) % 64)) return 2;
        }
    }
    search(0, 0, 0);
    std::printf("%d %d %d\n", visited, passing, example);
}
