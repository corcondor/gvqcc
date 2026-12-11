// Group 74 required inversions on 29 independent coordinates.
// The existing projection excludes wires 18,19,20,28,32,33, and equality
// q25=q31 removes q25.  A 2^29-bit bitmap tests forbidden words exactly.
// Adapted from measured-parity/grow.cpp. Original circuit Syed Asad Ali.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using U = uint64_t;
constexpr int positives = 74, count = 4, cap = 19;
static uint8_t reject[1 << 26];
static U hull[1 << (cap - 1)];
struct Point {
  U packed;
  bool rare;
};
Point project(U word) {
  U x = 0;
  int k = 0;
  for (int b = 0; b < 36; b++)
    if (b != 18 && b != 19 && b != 20 && b != 25 && b != 28 && b != 32 &&
        b != 33)
      x |= ((word >> b) & 1) << k++;
  auto s = [word](int b) { return (word >> b) & 1; };
  U tag = (s(24) ^ s(31)) | ((s(29) ^ s(31)) << 1) | (s(21) << 2);
  return {x, tag == 0 || tag == 6};
}
bool accept(U candidate, int &size) {
  if (!size) {
    hull[size++] = candidate;
    return true;
  }
  U d = candidate ^ hull[0];
  // The zeroth translated point is the candidate itself. Any other
  // forbidden or reserved positive in the translated hull rules it out.
  for (int j = 1; j < size; j++) {
    U a = hull[j] ^ d;
    if (reject[a >> 3] & (1 << (a & 7)))
      return false;
  }
  for (int j = 0; j < size; j++)
    hull[size + j] = hull[j] ^ d;
  size *= 2;
  return true;
}
int main(int argc, char **argv) {
  int needed = (argc > 1 ? std::atoi(argv[1]) : 1);
  std::vector<Point> pts;
  U word;
  while (std::cin >> word) {
    auto p = project(word);
    pts.push_back(p);
    reject[p.packed >> 3] |= 1 << (p.packed & 7);
  }
  if (pts.size() != 55628 + positives)
    return 2;
  std::mt19937 rng(44);
  std::vector<int> order(positives);
  std::iota(order.begin(), order.end(), 0);
  for (int trial = 1; trial <= 3000; trial++) {
    std::shuffle(order.begin(), order.end(), rng);
    std::stable_sort(order.begin(), order.end(),
                     [&](int i, int j) { return pts[i].rare < pts[j].rare; });
    std::vector<int> group(positives, -1);
    int total = 0;
    for (int j = 0; j < count; j++) {
      int len = 0;
      for (int i : order) {
        if (group[i] >= 0 || (j >= 2 && !pts[i].rare))
          continue;
        if (accept(pts[i].packed, len)) {
          group[i] = j;
          total++;
          if (len == (1 << (cap - 1)))
            break;
        }
      }
    }
    if (total == positives && --needed == 0) {
      std::cerr << "Complete partition at trial " << trial << "\n";
      for (int j : group)
        std::cout << j << " ";
      std::cout << '\n';
      return 0;
    }
  }
  return 3;
}
