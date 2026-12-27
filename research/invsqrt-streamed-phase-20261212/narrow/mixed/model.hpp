#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <vector>
using namespace std;
using ll = long long;
constexpr int W = 43, N = 3133452;
struct Term {
  double lin[24], sq[20];
};
static vector<Term> allD[11];

static constexpr int n0 = 30, n1 = 18, n2 = 10;
static void setup() {
  const int extra[4] = {0, 2, 3, 3};
  const int qcut = 40, drop = 3;
  const int K = 40;
  struct Guard {
    int z, wt;
    array<int, 3> mask;
  };
  vector<Guard> guards;
  // The coefficient planes are read in pairs. Recreate the gate scheduler's
  // exact grouping, then subtract the discarded parity from each selected bit.
  for (int start = 0; start < n2; start += 2) {
    map<pair<int, int>, vector<pair<int, int>>> group;
    for (int i = 0; i < 18; i++)
      for (int j = i; j < 18; j++) {
        int u = max(0, j - 14);
        if (i < 5 * u)
          continue;
        int e = 52 - i - j - (i != j), active = 0;
        for (int z = start; z < min(n2, start + 2); z++)
          if (e + n2 - z <= qcut - 2 * u - extra[u] -
                                (u == 0 && ((drop >> (n2 - z - 1)) & 1)))
            active |= 1 << z;
        if (active)
          group[{e, active}].push_back({i, j});
      }
    for (auto &entry : group) {
      auto &terms = entry.second;
      auto [e, active] = entry.first;
      for (int off = 0; off + 2 < (int)terms.size(); off += 3) {
        int u = 3;
        array<int, 3> ms;
        for (int t = 0; t < 3; t++) {
          auto [i, j] = terms[off + t];
          u = min(u, max(0, j - 14));
          ms[t] = (1 << i) | (1 << j);
        }
        for (int z = start; z < min(n2, start + 2); z++)
          if ((active & (1 << z)) && e + n2 - z + 2 * u >= K)
            guards.push_back({z, e + n2 - z, ms});
      }
    }
  }

  for (int s = 0; s <= 10; s++) {
    for (int D = 0; D < 32768; D += 1 << (2 * s)) {
      Term t{};
      int v = D << (s & 7), w = D << ((s >> 1) & 3);
      ll row[44] = {}, sq[44] = {};
      for (int i = 0; i < 22; i++)
        if ((v >> i) & 1) {
          int e = 31 - i, maxbits = n1;
          if (maxbits >= 0)
            row[maxbits] += 1LL << (W - e);
        }
      for (int j = 0; j < 18; j++)
        if ((w >> j) & 1)
          for (int i = 0; i <= j; i++)
            if ((w >> i) & 1) {
              int e = 52 - i - j - (i != j),
                  maxbits =
                      qcut - e - 2 * max(0, j - 14) - extra[max(0, j - 14)];
              if (j <= 14 && maxbits > 0 && ((drop >> (maxbits - 1)) & 1))
                maxbits--;
              if (maxbits >= 0)
                sq[maxbits] += 1LL << (W - e);
            }
      for (int z = 42; z >= 0; z--) {
        row[z] += row[z + 1];
        sq[z] += sq[z + 1];
      }
      for (int z = 0; z <= n1; z++)
        t.lin[z] = ldexp((double)row[n1 - z], n0 + 10 - s - W - n1 + z);
      for (int z = 0; z <= n2; z++)
        t.sq[z] = ldexp((double)sq[n2 - z], n0 + 10 - s - W - n2 + z);
      for (auto &g : guards) {
        int parity = 0;
        for (int m : g.mask)
          parity ^= ((w & m) == m);
        if (parity)
          t.sq[g.z] -= ldexp(1., n0 + 10 - s - g.wt);
      }
      allD[s].push_back(t);
    }
  }
}
