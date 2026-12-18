#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std;
using W = uint64_t;
using U = uint32_t;
struct Basis {
  U x[32] = {};
  W h[32] = {};
  pair<U, W> solve(U v, W t, bool add = false) {
    while (v) {
      int j = __builtin_ctz(v);
      if (!x[j]) {
        if (add) {
          x[j] = v;
          h[j] = t;
        }
        break;
      }
      v ^= x[j];
      t ^= h[j];
    }
    return {v, t};
  }
};
int n, k;
U Q[64][64], L[64], c;
W E[64];
U d, F[64][64], M[64];
U value(W z) {
  U t = c;
  for (; z; z &= z - 1) {
    int j = __builtin_ctzll(z);
    t ^= L[j];
    for (W w = z & (z - 1); w; w &= w - 1)
      t ^= Q[j][__builtin_ctzll(w)];
  }
  return t;
}
const int b = 10;
using vec = __m512i;
vec delta[1 << b];
U sdelta[1 << b];
int jj[1 << b];
vector<W> solve(int count) {
  Basis B;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < i; j++)
      B.solve(Q[i][j], 0, true);
  k = 0;
  for (int i = 0; i < n; i++) {
    auto [v, h] = B.solve(L[i], 1ull << i, true);
    if (!v)
      E[k++] = h;
  }
  auto [u, h] = B.solve(c, 0);
  if (u)
    return {};
  vector<W> out;
  d = value(h);
  for (int i = 0; i < k; i++) {
    M[i] = value(h ^ E[i]) ^ d;
    for (int j = 0; j < i; j++)
      F[j][i] = F[i][j] = value(h ^ E[i] ^ E[j]) ^ d ^ M[i] ^ M[j];
  }
  assert(k >= b + 4);
  alignas(64) U z[16];
  for (int i = 0; i < 16; i++) {
    z[i] = d;
    for (int j = 0; j < 4; j++)
      if (i >> j & 1) {
        z[i] ^= M[j];
        for (int l = 0; l < j; l++)
          if (i >> l & 1)
            z[i] ^= F[j][l];
      }
  }
  vec base = _mm512_load_si512(z);
  for (int t = 1; t < 1 << b; t++) {
    int j = 4 + __builtin_ctz(t);
    jj[t] = j;
    U v = M[j];
    for (int l = 0; l < b; l++)
      if (l + 4 != j && ((t ^ (t >> 1)) >> l & 1))
        v ^= F[j][l + 4];
    for (int i = 0; i < 16; i++) {
      z[i] = v;
      for (int l = 0; l < 4; l++)
        if (i >> l & 1)
          z[i] ^= F[j][l];
    }
    delta[t] = _mm512_load_si512(z);
  }
  vec corr[64];
  for (int i = 0; i < k; i++)
    corr[i] = _mm512_setzero_si512();
  for (W hi = 0; hi < (1ull << (k - 4 - b)); hi++) {
    W w = (hi ^ (hi >> 1)) << (4 + b);
    if (hi) {
      int j = b + 4 + __builtin_ctzll(hi);
      U v = M[j];
      for (W y = w; y; y &= y - 1)
        v ^= F[j][__builtin_ctzll(y)];
      for (int i = 0; i < 16; i++) {
        z[i] = v;
        for (int l = 0; l < 4; l++)
          if (i >> l & 1)
            z[i] ^= F[j][l];
      }
      base = _mm512_xor_si512(base, _mm512_load_si512(z));
      for (int i = 4; i < 4 + b; i++)
        corr[i] = _mm512_xor_si512(corr[i], _mm512_set1_epi32(F[j][i]));
    }
    vec state = base;
    auto check = [&](int i, U yes) {
      while (yes) {
        int m = __builtin_ctz(yes);
        W x = h;
        for (W y = w ^ ((i ^ (i >> 1)) << 4) ^ m; y; y &= y - 1)
          x ^= E[__builtin_ctzll(y)];
        assert(!value(x));
        out.push_back(x);
        yes &= yes - 1;
      }
    };
    U y = _mm512_testn_epi32_mask(state, state);
    if (y) {
      check(0, y);
      if (out.size() >= count)
        break;
    }
    for (int t = 1; t < 1 << b; t++) {
      state = _mm512_ternarylogic_epi32(state, delta[t], corr[jj[t]], 0x96);
      U yes = _mm512_testn_epi32_mask(state, state);
      if (yes) {
        check(t, yes);
        if (out.size() >= count)
          return out;
      }
    }
  }
  return out;
}
int main(int argc, char **argv) {
  int max = argc > 1 ? atoi(argv[1]) : 1;
  cin >> n;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      cin >> Q[i][j];
  for (int y = 0; y < 144; y++) {
    cin >> c;
    for (int i = 0; i < n; i++)
      cin >> L[i];
    auto out = solve(max);
    cout << y;
    for (auto x : out)
      cout << " " << x;
    cout << endl;
    if (!out.size() || y % 16 == 15)
      cerr << y << " k=" << k << " elapsed=" << clock() / double(CLOCKS_PER_SEC)
           << " count=" << out.size() << endl;
  }
}
