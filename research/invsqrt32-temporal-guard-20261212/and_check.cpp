// Exact independent feasibility check. Reads augmented rows [label,V] and the
// support (care) mask and tap masks, all little-endian in 64-bit chunks.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
using U = uint64_t;
using Row = std::array<U, 8>;
using Mask = std::array<U, 128>;
static Row rows[8192];
static Mask care;
bool inconsistent(const Mask &tap, bool one) {
  Row piv[512] = {};
  for (int k = 0; k < 128; ++k) {
    U mask = one ? tap[k] : (care[k] ^ tap[k]);
    while (mask) {
      int i = __builtin_ctzll(mask);
      mask &= mask - 1;
      Row r = rows[64 * k + i];
      int j = 7;
      for (;;) {
        while (j >= 0 && !r[j])
          --j;
        if (j < 0)
          break;
        int z = 64 * j + 63 - __builtin_clzll(r[j]);
        if (z == 0)
          return true;
        if (!piv[z][j]) {
          piv[z] = r;
          break;
        }
        for (int a = 0; a < 8; ++a)
          r[a] ^= piv[z][a];
      }
    }
  }
  return false;
}
int main() {
  if (fread(rows, sizeof rows, 1, stdin) != 1)
    return 1;
  if (fread(&care, sizeof care, 1, stdin) != 1)
    return 1;
  Mask tap;
  int n = 0, bad = 0;
  while (fread(&tap, sizeof tap, 1, stdin) == 1) {
    n++;
    if (!inconsistent(tap, false) && !inconsistent(tap, true))
      bad++;
  }
  printf("%d %d\n", n, bad);
}
