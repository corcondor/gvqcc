#include "model.hpp"
int main(int argc, char **argv) {
  if (argc != 3)
    return 2;
  string seq = argv[1], cuts = argv[2];
  if (seq.size() != 13 || count(seq.begin(), seq.end(), '2') != 6 ||
      count(seq.begin(), seq.end(), '3') != 7 || cuts.size() != 13)
    return 2;
  int skip[13], weight[13], radix[13], w = 1;
  for (int z = 0; z < 13; z++) {
    if (string("0123456789ABCDE").find(cuts[z]) == string::npos)
      return 2;
    skip[z] = cuts[z] >= 'A' ? cuts[z] - 'A' + 10 : cuts[z] - '0';
    if (skip[z] < 0 || skip[z] > 14)
      return 2;
    weight[z] = w;
    radix[z] = seq[z] - '0';
    w *= radix[z];
  }
  setup();
  constexpr int radius = 2, side = radius * 2 + 1;
  int bad = 0, seen = 0;
  double worst = 0;
  printf("[\n");
  for (int idx = 0; idx < 128; idx++) {
    int p = idx >> 6, j = idx & 63;
    const double h = 0.5 / 64, c = 1 + (j + 0.5) / 64,
                 a = 1 / std::sqrt((1 << p) * c);
    const double t4 = 35 * a / (128 * c * c * c * c);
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
          // d_i = L / weight_i mod radix_i. Truncation acts on
          // d_i * shifted D, before multiplication by weight_i.
          int high = a1 + i - radius;
          int v = D << (s & 7);
          ll bias = 0;
          for (int k = 0; k < 13; k++) {
            int omit = ((high % radix[k]) * v) & ((1 << skip[k]) - 1);
            bias += 1LL * omit * weight[k];
            high /= radix[k];
          }
          y -= ldexp(double(bias), n0 + 10 - s - 49);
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
  fprintf(stderr, "%s %s inputs=%d bad=%d bound=%.9g\n", argv[1], argv[2], seen,
          bad, worst);
}
