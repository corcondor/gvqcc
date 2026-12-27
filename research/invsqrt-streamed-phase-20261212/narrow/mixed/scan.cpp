#include "model.hpp"
#include <iostream>
int main(int argc, char **argv) {
  if (argc != 2)
    return 2;
  string mode = argv[1];
  if (mode != "all" && mode != "tune" && mode != "lower")
    return 2;
  setup();
  int L[128], q2[128][2], c0;
  for (int i = 0; i < 128; i++)
    if (scanf(" %d %d %d %d", &c0, &L[i], &q2[i][0], &q2[i][1]) != 4)
      return 3;
  // In each suffix class keep
  // only max lower and min upper bounds on the new intercept in 2^-30 units.
  struct Block {
    int shift;
    vector<int> d;
    vector<double> lo, hi;
  };
  vector<Block> bins[128];
  int count = 0;
  const int bits = 12;
  for (int idx = 0; idx < 128; idx++)
    for (int s = 0; s <= 10; s++) {
      int p = idx >> 6, j = idx & 63;
      int step = 2 * s + 1 - p;
      int groups = 1 << max(0, bits - 3 * s - 1 + p);
      vector<double> a(groups, -1e30), b(groups, 1e30);
      for (int n = 0; n < (int)allD[s].size(); n += 2 - p) {
        const Term &t = allD[s][n];
        int D = n << (2 * s), raw = (1 << 21) + (j << 15) + D;
        if (raw & ((1 << step) - 1))
          continue;
        int x = raw >> step;
        if (x > N)
          continue;
        ++count;
        double goal = ldexp(1. / sqrt(x), 40 - s);
        double y = goal + ldexp(double(L[idx]) * D, -9);
        for (int z = q2[idx][s & 1]; z; z &= z - 1)
          y -= t.sq[__builtin_ctz(z)];
        double tolerance = ldexp(goal, -24);
        int pos = (D >> step) & (groups - 1);
        a[pos] = max(a[pos], y - tolerance);
        b[pos] = min(b[pos], y + tolerance);
      }
      Block z;
      z.shift = s;
      for (int pos = 0; pos < groups; pos++)
        if (a[pos] > -1e20) {
          z.d.push_back(pos << (step + s));
          z.lo.push_back(a[pos]);
          z.hi.push_back(b[pos]);
        }
      if (!z.d.empty())
        bins[idx].push_back(move(z));
    }
  if (count != N)
    return 4;
  vector<string> keys;
  if (mode == "all") {
    string s = "2222223333333";
    do {
      keys.push_back(s);
    } while (next_permutation(s.begin(), s.end()));
  } else {
    string s;
    while (cin >> s) {
      if (s.size() != 13 || std::count(s.begin(), s.end(), '2') != 6 ||
          std::count(s.begin(), s.end(), '3') != 7)
        return 2;
      keys.push_back(s);
    }
  }
  for (const auto &key : keys) {
    int powers[13], rad[13], w = 1;
    for (int i = 0; i < 13; i++) {
      powers[i] = w;
      rad[i] = key[i] - '0';
      w *= rad[i];
    }
    int passes = mode == "all" ? 2 : mode == "tune" ? 2048 : 256;
    for (int pass = 0; pass < passes; pass++) {
      int precision = mode == "all" ? 11 + pass : 11;
      int omit[13], total = 0;
      string code;
      for (int i = 0; i < 13; i++) {
        int skip = max(0, precision - (31 - __builtin_clz(powers[i])));
        if (mode != "all" && (pass >> i & 1))
          skip = max(0, skip + (mode == "tune" ? 1 : -1));
        code += "0123456789ABCD"[skip];
        omit[i] = (1 << skip) - 1;
        total += skip;
      }
      double worst = 1e30;
      int bad = 0;
      for (int idx = 0; idx < 128; idx++) {
        int d[13], coeff = L[idx];
        for (int k = 0; k < 13; k++) {
          d[k] = coeff % rad[k];
          coeff /= rad[k];
        }
        double lower = -1e30, upper = 1e30;
        for (auto &z : bins[idx]) {
          const int m = z.d.size();
          int delta[4096] = {};
          for (int k = 0; k < 13; k++)
            if (d[k] && omit[k]) {
              const int a = d[k], b = omit[k], c = powers[k];
              for (int j = 0; j < m; j++)
                delta[j] += (z.d[j] * a & b) * c;
            }
          double f = ldexp(1., -9 - z.shift);
          double mn = 1e30, mx = -1e30;
          for (int j = 0; j < m; j++) {
            mx = max(mx, z.lo[j] - delta[j] * f);
            mn = min(mn, z.hi[j] - delta[j] * f);
          }
          lower = max(lower, mx);
          upper = min(upper, mn);
        }
        double center = round(.5 * (lower + upper));
        double slack = min(center - lower, upper - center);
        bad += (slack <= 0);
        if (bad && mode != "all")
          break;
        worst = min(worst, slack);
      }
      if (!bad || mode == "all")
        printf("%s %s %d %d %.10g\n", key.c_str(), code.c_str(), 293 - total,
               bad, worst);
    }
  }
}
