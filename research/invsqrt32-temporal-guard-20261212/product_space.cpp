// GF(2) row echelon over packed signal values. Columns index forced inputs.
// Last row is y. Solve for a right null vector of the other rows with y.w=1.
// Each eight-column slab uses a temporary table of 256 linear combinations.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
using Word = uint64_t;
int main() {
  int n, words;
  if (scanf("%d%d", &n, &words) != 2 || getchar() != '\n' || n <= 0 ||
      words <= 0)
    return 1;
  vector<Word> data((size_t)(n + 1) * words), table(256 * words);
  if (fread(data.data(), sizeof(Word), data.size(), stdin) != data.size())
    return 2;
  vector<Word *> row(n + 1);
  for (int j = 0; j <= n; j++)
    row[j] = data.data() + (size_t)j * words;
  auto add = [&](Word *__restrict dst, const Word *__restrict src, int start) {
    for (int z = start; z < words; z++)
      dst[z] ^= src[z];
  };
  vector<int> pivots;
  int rank = 0;
  for (int byte = 0; byte < words * 8 && rank < n; byte++) {
    int start = byte / 8, shift = 8 * (byte % 8), base = rank;
    int pat[8] = {};
    auto get = [&](const Word *r) { return int((r[start] >> shift) & 255); };
    for (int j = base; j < n; j++) {
      Word *v = row[j];
      int m = get(v);
      // Only eliminate high bits in this slab. The first unowned
      // bit supplies a pivot. Rows swapped out have zero slab.
      while (m) {
        int b = 31 - __builtin_clz(m);
        if (!pat[b]) {
          pat[b] = rank + 1;
          pivots.push_back(byte * 8 + b);
          swap(row[j], row[rank++]);
          break;
        }
        add(v, row[pat[b] - 1], start);
        m = get(v);
      }
      if (rank == base + 8)
        break;
    }
    if (rank == base)
      continue;
    // Each row's pivot is the highest remaining bit of this byte.
    // Within this byte solve in increasing bit order later.
    Word *saved[8];
    int cnt = 0;
    for (int b = 7; b >= 0; --b)
      if (pat[b]) {
        saved[cnt] = row[pat[b] - 1];
        pivots[base + cnt] = byte * 8 + b;
        pat[b] = base + (++cnt);
      }
    for (int j = 0; j < cnt; ++j)
      row[base + j] = saved[j];
    // Build the exact reduction for any slab pattern. If rank deficient,
    // all rows were already reduced except y, which may retain a free bit.
    if (rank - base < 8) {
      for (int b = 7; b >= 0; --b)
        if (pat[b] && (get(row[n]) >> b & 1))
          add(row[n], row[pat[b] - 1], start);
      continue;
    }
    for (int j = 1; j < 256; j++) {
      int h = 31 - __builtin_clz(j);
      auto a = row[pat[h] - 1];
      auto prev = &table[(j ^ get(a)) * words];
      auto next = &table[j * words];
      for (int z = start; z < words; z++)
        next[z] = a[z] ^ prev[z];
    }
    for (int j = rank; j <= n; j++) {
      int v = get(row[j]);
      if (v)
        add(row[j], &table[v * words], start);
    }
  }
  fprintf(stderr, "signal rows %d rank %d\n", n, rank);
  vector<Word> w(words);
  int k = 0;
  while (k < words && !row[n][k])
    k++;
  if (k == words)
    return 3;
  w[k] = row[n][k] & (-row[n][k]);
  // Back-substitute in reverse slab order and from low bits to high bits.
  for (int j = rank - 1; j >= 0; --j) {
    Word dot = 0;
    for (int z = 0; z < words; z++)
      dot ^= w[z] & row[j][z];
    if (__builtin_parityll(dot))
      w[pivots[j] / 64] ^= Word(1) << (pivots[j] % 64);
  }
  fwrite(w.data(), sizeof(Word), words, stdout);
}
