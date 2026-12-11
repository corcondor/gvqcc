// 34Q mixed-radix search. Derived from narrow/p.cpp (PR 685).
// Usage: fit RADICES SKIPS EDGE DROP MODE. SKIPS encodes 0,1,... as A,B,...
// mode 0: parent seed and conservative relative fit
// mode 1: maximize lower bound on absolute margin (two s parity classes)
// mode 2,3: same as 1 with plain Taylor, or without quartic, respectively.
// mode 4: same as 1 with no local coefficient search (intercept still fitted).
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
  double sq[12];
};
static vector<Term> allD[11];
constexpr int n0=30, n1=18, n2=10, qcut=40, K=40;
static void init(const int *extra, int drop) {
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
      int w = D << ((s >> 1) & 3);
      ll sq[44] = {};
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
        sq[z] += sq[z + 1];
      }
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

#ifndef EXACT_REPLAY
int main(int argc, char **argv) {
  if (argc != 6) return 2;
  const char *rad = argv[1], *sk = argv[2];
  int len = strlen(rad), capacity = 1, weights[20], omit[20], size = 1;
  if (len > 18 || strlen(sk) != len || strlen(argv[3]) != 3) return 2;
  for (int k=0;k<len;k++) {
    int r=rad[k]-'0', z=sk[k]-'A';
    if ((r!=2 && r!=3) || z<0 || z>14) return 2;
    weights[k]=capacity;
    capacity *= r;
    omit[k]=(1<<z)-1;
    size=max(size,1<<z);
  }
  if (capacity < 131072 || capacity>1000000) return 2;
  int mode=atoi(argv[5]);
  bool use_t4 = mode != 2 && mode != 3;
  const int extra[4] = {0, argv[3][0]-'0',argv[3][1]-'0',argv[3][2]-'0'};
  const int drop=atoi(argv[4]);
  if (mode < 0 || mode > 4 || drop < 0 || any_of(extra,extra+4,[](int k){return k<0||k>9;})) return 2;
  init(extra,drop);
  int radius = mode==4 ? 0 : 2, side = radius * 2 + 1;
  int bad = 0, seen = 0;
  double worst = 0, margin = 1e15;
  printf("[\n");
  for (int idx = 0; idx < 128; idx++) {
    int p = idx >> 6, j = idx & 63;
    const double h = 0.5 / 64, c = 1 + (j + 0.5) / 64,
                 a = 1 / std::sqrt((1 << p) * c);
    const double t4 = use_t4 ? 35 * a / (128 * c * c * c * c) : 0.;
    const double slope = a * (-0.5 / c - (mode==2 ? 0. : 15 * h * h / (64 * c * c * c))),
                 quad = .375 * a / (c * c) + t4 * h * h;
    // Optimize the intercept analytically for every slope and curvature pair.
    // Any constant shift from the quartic term is absorbed by the minimax
    // midpoint.
    int a1 = round(ldexp(-slope + 2 * quad * h, n1));
    int a2[2] = {(int)round(ldexp(quad, n2)), (int)round(ldexp(quad, n2 + 1))};
    // Above the largest omitted position, the product is radix-independent.
    // Reuse the low-part correction for all residuals with the same suffix.
    vector<ll> loss[5];
    for (int l=0;l<side;l++) {
      int b=a1+l-radius;
      if (b<0 || b>=capacity) return 4;
      loss[l].assign(size,0);
      for(int k=0;k<len;k++) if (omit[k]) {
        int digit=b/weights[k]%(rad[k]-'0');
        for(int t=0;t<size;t++)
          loss[l][t] += (ll)weights[k]*((digit*t)&omit[k]);
      }
    }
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
          int v = D << (s & 7);
          ll prod = (ll)b * v - loss[i][v & (size-1)];
          double y = goal + prod * (1. / (1 << (9+s)));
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
    double score=1e12, bound=0, best_margin=-1e30;
    const double tol = ldexp(1./sqrt((1<<p)*(c+h)),n0-24);
    const double scale = ldexp(1e12, -n0-10);

    int z0 = 0, z1 = 0, z2 = 0, z3 = 0;
    for (int l = 0; l < side; l++)
      for (int q = 0; q < side; q++)
        for (int r = 0; r < side; r++) {
          double low = min(lo[0][l][q], lo[1][l][r]),
                 high = max(hi[0][l][q], hi[1][l][r]);
          // Even s has unit scale, odd s has at least twice the scale.
          // For trial margin m, shrink the feasible intercept interval
          // by m for s even and m/2 for s odd. Its limiting intersection
          // is a pair of opposite constraints. Test adjoining integers.
          double L[2] = {lo[0][l][q],lo[1][l][r]};
          double H[2] = {hi[0][l][q],hi[1][l][r]};
          double pos=(low+high)*.5;
          if (mode) {
            double d=1e30;
            for(int a=0;a<2;a++)for(int b=0;b<2;b++)
              d=min(d,(L[a]-H[b]+2*tol)/((a?.5:1.)+(b?.5:1.)));
            pos=max(H[0]-tol+d,H[1]-tol+.5*d);
          }
          for(int trial=0;trial<=(mode!=0);trial++) {
            int v=clamp(mode?(int)floor(pos)+trial:(int)round(pos),0,(1<<n0)-1);
            double ratio=max(high-v,v-low)/tol;
            double m=min(tol-max(H[0]-v,v-L[0]),2*(tol-max(H[1]-v,v-L[1])))*scale;
            double obj=mode?-m:ratio;
            if (obj<score || (obj==score && ratio<bound)) {
              score=obj; bound=ratio; best_margin=m;
              z0=v; z1=a1+l-radius; z2=a2[0]+q-radius; z3=a2[1]+r-radius;
            }
          }
        }
    bad += bound >= 1;
    worst = max(worst, bound);
    margin=min(margin,best_margin);
    printf("[%d,%d,%d,%d]%s\n", z0, z1, z2, z3, idx == 127 ? "" : ",");
  }
  printf("]\n");
  if (seen != N)
    return 3;
  fprintf(stderr, "%d %.10f %.10f\n",bad,worst,margin);
}
#endif
