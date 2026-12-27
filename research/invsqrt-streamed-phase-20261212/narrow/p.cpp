// Integer coefficient search for the 34-qubit hybrid schedule.
// Build and run with the parameters in verify_narrow.sh. The last four
// arguments are cutoff reductions at j=15..17 and a reduced-column mask.
// An optional seven-digit SKIP lists omitted positions per trit (LSB first).
// The verifier makes the final decision with exact phase units.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>
using namespace std;
using ll = long long;
constexpr int W = 43, N = 3133452;
struct Term {
  double lin[24], sq[20];
};
static vector<Term> allD[11];
int main(int argc, char **argv) {
  const char *skip = getenv("SKIP");
  if (!skip)
    skip = "5421000";
  if (strlen(skip) != 7 || strspn(skip, "0123456789") != 7)
    return 2;
  if (argc != 11)
    return 2;
  bool use_t4 = true;
  const int extra[4] = {0, atoi(argv[7]), atoi(argv[8]), atoi(argv[9])};
  int n0 = atoi(argv[1]), n1 = atoi(argv[2]), n2 = atoi(argv[3]),
      lcut = atoi(argv[4]), qcut = atoi(argv[5]);
  const int drop = atoi(argv[10]);
  if (drop < 0 ||
      any_of(extra, extra + 4, [](int k) { return k < 0 || k > 20; }))
    return 2;
  const int K = atoi(argv[6]);
  if ((n0 < 27 || n0 > 30) || n1 < 15 || n1 > 21 || n2 < 9 || n2 > 15 ||
      lcut > 42 || qcut > 42 || lcut < 1 || qcut < 1)
    return 2;
  if (n0 != 30 || n1 != 18 || n2 != 10 || lcut != 38 || qcut != 40 || K != 40)
    return 2;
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
  int radius = 2, side = radius * 2 + 1;
  for (int s = 0; s <= 10; s++) {
    for (int D = 0; D < 32768; D += 1 << (2 * s)) {
      Term t{};
      int v = D << (s & 7), w = D << ((s >> 1) & 3);
      ll row[44] = {}, sq[44] = {};
      for (int i = 0; i < 22; i++)
        if ((v >> i) & 1) {
          int e = 31 - i, maxbits = max(12, lcut - e - max(0, i - 14));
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
  int bad = 0, seen = 0;
  double worst = 0;
  printf("[\n");
  for (int idx = 0; idx < 128; idx++) {
    int p = idx >> 6, j = idx & 63;
    const double h = 0.5 / 64, c = 1 + (j + 0.5) / 64,
                 a = 1 / std::sqrt((1 << p) * c);
    const double t4 = use_t4 ? 35 * a / (128 * c * c * c * c) : 0.;
    const double slope = a * (-0.5 / c - 15 * h * h / (64 * c * c * c)),
                 quad = .375 * a / (c * c) + t4 * h * h;
    // Optimize the intercept analytically for every slope and curvature pair.
    // Any constant shift from the quartic term is absorbed by the minimax
    // midpoint.
    int a1 = round(ldexp(-slope + 2 * quad * h, n1));
    int a2[2] = {(int)round(ldexp(quad, n2)), (int)round(ldexp(quad, n2 + 1))};
    double lo[2][11][11], hi[2][11][11];
    for (int u = 0; u < 2; u++)
      for (int l = 0; l < side; l++)
        for (int q = 0; q < side; q++)
          lo[u][l][q] = 1e15, hi[u][l][q] = -1e15;
    for (int s = 0; s <= 10; s++) {
      int u = s % 2, shift = 2 * s + 1 - p;
      vector<double> linear[11], square[11];
      for (size_t n = 0; n < allD[s].size(); n += 2 - p) {
        const Term &t = allD[s][n];
        int D = n << (2 * s);
        int raw = (1 << 21) + (j << 15) + D;
        if ((raw & ((1 << shift) - 1)) != 0)
          continue;
        int x = raw >> shift;
        if (x > N)
          continue;
        ++seen;
        double goal = ldexp(1. / sqrt(x), n0 + 10 - s);
        for (int i = 0; i < side; i++) {
          int b = a1 + i - radius;
          double y = goal;
          while (b) {
            y += t.lin[__builtin_ctz(b)];
            b &= b - 1;
          }
          int high = (a1 + i - radius) >> 6;
          int v = D << (s & 7);
          for (int k = 0, w = 1; k < 7; k++, high /= 3, w *= 3) {
            // Product of the shifted residual with one digit, in {0,v,2v}.
            int omit = ((high % 3) * v) & ((1 << (skip[k] - '0')) - 1);
            if (omit)
              y -= ldexp((double)(omit * w), n0 + 10 - s - 43);
          }
          linear[i].push_back(y);
          int z = a2[u] + i - radius;
          double q = 0;
          while (z) {
            q += t.sq[__builtin_ctz(z)];
            z &= z - 1;
          }
          square[i].push_back(q);
        }
      }
      for (int l = 0; l < side; l++)
        for (int q = 0; q < side; q++) {
          double r = lo[u][l][q], R = hi[u][l][q];
          for (size_t t = 0; t < linear[l].size(); t++) {
            double y = linear[l][t] - square[q][t];
            r = min(r, y);
            R = max(R, y);
          }
          lo[u][l][q] = r;
          hi[u][l][q] = R;
        }
    }
    double score = 1e12;
    int z0 = 0, z1 = 0, z2 = 0, z3 = 0;
    for (int l = 0; l < side; l++)
      for (int q = 0; q < side; q++)
        for (int r = 0; r < side; r++) {
          double low = min(lo[0][l][q], lo[1][l][r]),
                 high = max(hi[0][l][q], hi[1][l][r]);
          int v = round((low + high) * .5);
          double ratio =
              max(high - v, v - low) * ldexp(sqrt((1 << p) * (c + h)), 24 - n0);
          if (ratio < score) {
            score = ratio;
            z0 = v;
            z1 = a1 + l - radius;
            z2 = a2[0] + q - radius;
            z3 = a2[1] + r - radius;
          }
        }
    bad += score >= 1;
    worst = max(worst, score);
    printf("[%d,%d,%d,%d]%s\n", z0, z1, z2, z3, idx == 127 ? "" : ",");
  }
  printf("]\n");
  if (seen != N)
    return 3;
  fprintf(stderr, "inputs=%d, guard planes=%zu, quartic=%d\n", seen,
          guards.size(), (int)use_t4);
  fprintf(stderr,
          "%d %d %d %d %d floor=%d edge=%d%d%d drop=%d bad=%d ratio=%.8f\n", n0,
          n1, n2, lcut, qcut, K, extra[1], extra[2], extra[3], drop, bad,
          worst);
}
