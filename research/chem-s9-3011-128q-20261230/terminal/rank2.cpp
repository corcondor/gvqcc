// Input: two u32 sizes (rows, columns), then little-endian u64 rows, padded
// individually to word boundaries. Output: the rank over GF(2).
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <vector>

using Word = std::uint64_t;

static inline void add(Word *dst, const Word *src, int start, int stride) {
    for (int j = start; j < stride; ++j) dst[j] ^= src[j];
}

// Build a block of pivots in reduced form. Each remaining row then needs just
// one XOR from the table of all combinations of that pivot block.
int main() {
    std::uint32_t m, n;
    if (std::fread(&m, 4, 1, stdin) != 1 || std::fread(&n, 4, 1, stdin) != 1) return 1;
    if (m > 120000 || n > 60000) return 2;
    const int stride = (n + 63) / 64;
    std::vector<Word> mat(std::size_t(m) * stride);
    if (std::fread(mat.data(), sizeof(Word), mat.size(), stdin) != mat.size()) return 3;
    auto row = [&](int i) { return mat.data() + std::size_t(i) * stride; };
    constexpr int B = 7;
    std::vector<Word> work((1 << B) * stride);
    auto at = [&](int i) { return work.data() + i * stride; };
    int r = 0;
    for (int col = 0; col < int(n) && r < int(m); col += B) {
        int low = col / 64, high = std::min(int(n), col + B);
        int pc[B], count = 0;
        for (int j = col; j < high && r + count < int(m); ++j) {
            int p = r + count;
            for (; p < int(m); ++p) {
                Word *a = row(p);
                for (int b = 0; b < count; ++b)
                    if ((a[pc[b] / 64] >> (pc[b] % 64)) & 1)
                        add(a, row(r + b), low, stride);
                if ((a[j / 64] >> (j % 64)) & 1) break;
            }
            if (p == int(m)) continue;
            if (p != r + count)
                std::swap_ranges(row(p) + low, row(p) + stride, row(r + count) + low);
            for (int b = 0; b < count; ++b) {
                Word *a = row(r + b);
                if ((a[j / 64] >> (j % 64)) & 1) add(a, row(r + count), low, stride);
            }
            pc[count++] = j;
        }
        if (count == 0) continue;
        unsigned mask = 0;
        for (int b = 0; b < count; ++b) mask |= 1u << (pc[b] - col);
        for (int z = 1; z < (1 << count); ++z) {
            Word *a = at(z), *b = at(z & (z - 1)), *c = row(r + __builtin_ctz(z));
            for (int k = low; k < stride; ++k) a[k] = b[k] ^ c[k];
        }
        unsigned index[1 << B] = {};
        for (unsigned v = 0; v < 1u << B; ++v)
            for (int b = 0; b < count; ++b)
                index[v] |= ((v >> (pc[b] - col)) & 1u) << b;
        const int offset = col % 64;
        for (int p = r + count; p < int(m); ++p) {
            Word *a = row(p);
            Word v = a[low] >> offset;
            if (offset + high - col > 64) v |= a[low + 1] << (64 - offset);
            int z = index[v & mask];
            if (z) add(a, at(z), low, stride);
        }
        r += count;
    }
    std::printf("%d\n", r);
}
