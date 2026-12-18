#include <bits/stdc++.h>
using namespace std;
using U = uint32_t;
using X = __uint128_t;
using W = uint64_t;
const int K = 9;
U F[120][120];
W Q[160][160], D[160];
int n, m;
W c;
int main(int argc, char **argv) {
  cin >> n >> m >> c;
  for (int i = 0; i < n; i++)
    cin >> D[i];
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      cin >> Q[i][j];
  mt19937_64 rng(atoi(argv[1]));
  W steps = 0;
  for (int iter = 0; iter < atoi(argv[2]); iter++) {
    W a = rng(), b = rng() & ((1ull << (m - 64)) - 1);
    W h = c;
    W lin[64] = {};
    for (int i = m; i < n; i++)
      lin[i - m] = D[i];
    for (int i = 0; i < m; i++)
      if (i < 64 ? (a >> i & 1) : (b >> (i - 64) & 1)) {
        h ^= D[i];
        for (int j = m; j < n; j++)
          lin[j - m] ^= Q[i][j];
        for (W t = a & (i < 64 ? (1ull << i) - 1 : ~0ULL); t; t &= t - 1)
          h ^= Q[i][__builtin_ctzll(t)];
        if (i >= 64)
          for (W t = b & ((1ull << (i - 64)) - 1); t; t &= t - 1)
            h ^= Q[i][64 + __builtin_ctzll(t)];
      }
    W E[16] = {}, P[16] = {}, T[48] = {};
    int r = 0;
    for (int i = 0; i < n - m; i++) {
      W t = lin[i] & 65535, w = 1ull << i;
      while (t) {
        int j = __builtin_ctz(t);
        if (!E[j]) {
          E[j] = t;
          P[j] = w;
          break;
        }
        t ^= E[j];
        w ^= P[j];
      }
      if (!t)
        T[r++] = w;
    }
    W t = h & 65535, y = 0;
    while (t) {
      int j = __builtin_ctz(t);
      if (!E[j])
        break;
      t ^= E[j];
      y ^= P[j];
    }
    if (t)
      continue;
    auto val = [&](W x) {
      W z = h;
      for (W j = x; j; j &= j - 1) {
        int i = __builtin_ctzll(j);
        z ^= lin[i];
        for (W u = j & (j - 1); u; u &= u - 1)
          z ^= Q[m + i][m + __builtin_ctzll(u)];
      }
      return U(z >> 16);
    };
    U z = val(y), l[64];
    for (int i = 0; i < r; i++)
      l[i] = val(y ^ T[i]) ^ z;
    for (int i = 0; i < r; i++)
      for (int j = 0; j < i; j++)
        F[i][j] = F[j][i] = val(y ^ T[i] ^ T[j]) ^ l[i] ^ l[j] ^ z;
    U delta[1 << K];
    U d[K] = {};
    for (int i = 1; i < 1 << K; i++) {
      int j = __builtin_ctz(i);
      U g = (i ^ (i >> 1)) & ~(1 << j);
      U w = l[j];
      for (; g; g &= g - 1)
        w ^= F[j][__builtin_ctz(g)];
      delta[i] = w;
    }
    for (W hh = 0; hh < 1ULL << (r - K); hh++) {
      W g = (hh ^ (hh >> 1)) << K;
      if (hh) {
        int j = K + __builtin_ctzll(hh);
        z ^= l[j];
        for (W v = g; v; v &= v - 1)
          z ^= F[j][__builtin_ctzll(v)];
        for (int i = 0; i < K; i++)
          d[i] ^= F[i][j];
      }
      U t = z;
      auto test = [&](U i) {
        W k = y;
        for (W j = g ^ (i ^ (i >> 1)); j; j &= j - 1)
          k ^= T[__builtin_ctzll(j)];
        assert(!val(k));
        cout << a << " " << b << " " << k << " " << iter << " " << steps << " "
             << clock() / double(CLOCKS_PER_SEC) << endl;
      };
      if (!t)
        test(0);
      for (int i = 1; i < 1 << K; i++) {
        t ^= d[__builtin_ctz(i)] ^ delta[i];
        if (!t)
          test(i);
      }
      steps += 1 << K;
    }
    if (iter % 10000 == 0)
      cerr << "iter " << iter << " elapsed " << clock() / double(CLOCKS_PER_SEC)
           << endl;
  }
}
