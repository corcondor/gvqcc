#include <bits/stdc++.h>
using namespace std;
using U = uint64_t;
using X = __uint128_t;
istream &operator>>(istream &is, X &v) {
  string s;
  is >> s;
  v = 0;
  for (char c : s)
    v = v * 10 + (c - '0');
  return is;
}
inline int ix(X x) {
  return (U)x ? __builtin_ctzll((U)x) : 64 + __builtin_ctzll(x >> 64);
}
struct Quo {
  X p[128] = {};
  int rank = 0;
  void add(X x) {
    while (x) {
      int i = ix(x);
      if (!p[i]) {
        p[i] = x;
        rank++;
        return;
      }
      x ^= p[i];
    }
  }
  X red(X x) {
    X u = 0;
    while (x) {
      int i = ix(x);
      if (!p[i]) {
        u ^= x & -x;
        x &= x - 1;
      } else
        x ^= p[i];
    }
    return u;
  }
};
const int N = 1024;
int W[5] = {72, 152, 374, 10, 881};
int r[N];
vector<int> ma[6];
int proj(int m) {
  int x = 0;
  for (int i = 0; i < 5; i++)
    x |= __builtin_parity(m & W[i]) << i;
  return x;
}
X q[N], h;
struct PPair {
  int a, b;
  vector<int> lm;
};
vector<PPair> ps;
inline int bit(int x) { return x & -x; }
inline int pc(int x) { return __builtin_popcount(x); }

int n, m;
void planes(int a0 = 0, int b0 = 0) {
  for (int a = 1; a < N; a++)
    if (r[a])
      for (int b = a + 1; b < N; b++)
        if (b < (b ^ a) && r[b] && r[b ^ a] && (!a0 || (a0 == a && b0 == b)))
          ps.push_back({a, b, {}});
  cerr << "plane count " << ps.size() << endl;
  long kept = 0, checked = 0;
  for (int s = 1; s < N; s++)
    if (r[s]) {
      // First reduce by s times cubics, then by P*(1,s) times quadratics.
      Quo base;
      X z[N] = {};
      for (int k : ma[4])
        for (int v = s; v; v &= v - 1)
          z[k] ^= q[k | bit(v)];
      for (int k : ma[3]) {
        X t = 0;
        for (int v = s; v; v &= v - 1)
          t ^= q[k | bit(v)];
        base.add(t);
      }
      X target = base.red(h);
      U mask1 = 0, mask2 = 0;
      for (int i = 0; i < n; i++)
        if (!base.p[i]) {
          if (i < 64)
            mask1 |= 1UL << i;
          else
            mask2 |= 1UL << (i - 64);
        }
      assert(__builtin_popcountll(mask1) < 64);
      auto pack = [&](X t) {
        return __builtin_ia32_pext_di((U)t, mask1) |
               (__builtin_ia32_pext_di((U)(t >> 64), mask2)
                << __builtin_popcountll(mask1));
      };
      U f = pack(target);
      U u[N] = {}, v[N] = {};
      for (int t : ma[4])
        u[t] = pack(base.red(q[t])), v[t] = pack(base.red(z[t]));

      static U up[N][N], vp[N][N];
      for (int a = 1; a < N; a++)
        for (int k : ma[3]) {
          up[a][k] = up[a ^ bit(a)][k] ^ u[k | bit(a)];
          vp[a][k] = vp[a ^ bit(a)][k] ^ v[k | bit(a)];
        }
      for (auto &p : ps) {
        int a = p.a, b = p.b;
        if (!r[s ^ a] || !r[s ^ b] || !r[s ^ a ^ b])
          continue;
        checked++;
        U piv[64] = {};
        for (int k : ma[2]) {
          U x = 0, y = 0;
          for (int jj = b & ~k; jj; jj &= jj - 1) {
            int t = k | bit(jj);
            x ^= up[a][t];
            y ^= vp[a][t];
          }
          while (x) {
            int l = __builtin_ctzll(x);
            if (!piv[l]) {
              piv[l] = x;
              break;
            }
            x ^= piv[l];
          }
          while (y) {
            int l = __builtin_ctzll(y);
            if (!piv[l]) {
              piv[l] = y;
              break;
            }
            y ^= piv[l];
          }
        }
        U x = f;
        while (x) {
          int l = __builtin_ctzll(x);
          if (!piv[l])
            break;
          x ^= piv[l];
        }
        if (!x) {
          p.lm.push_back(s);
          kept++;
        }
      }
    }
  cerr << "tested " << checked << " kept " << kept << endl;
  for (auto &p : ps)
    if (p.lm.size()) {
      cout << p.a << " " << p.b;
      for (auto x : p.lm)
        cout << " " << x;
      cout << "\n";
    }
}
struct NBase {
  U p[64] = {};
  inline bool solve(U x) {
    while (x) {
      int i = __builtin_ctzll(x);
      if (!p[i])
        return false;
      x ^= p[i];
    }
    return true;
  }
  inline void add(U x) {
    while (x) {
      int i = __builtin_ctzll(x);
      if (!p[i]) {
        p[i] = x;
        return;
      }
      x ^= p[i];
    }
  }
};
static U R[1024][1024], K[1024][1024];
static int ok[1024];
void check(const char *filename) {
  int a, b, tested = 0, skipped = 0;
  long ct = 0, valid = 0, trip = 0, sol = 0;
  string s;
  ifstream data(filename);
  assert(data);
  while (getline(data, s)) {
    istringstream in(s);
    in >> a >> b;
    vector<int> vs;
    ++tested;
    while (in >> m)
      vs.push_back(m), ok[m] = tested;
    if (vs.size() < 7)
      continue;
    // Work modulo P times all polynomials of degree <= 2.
    Quo B;
    X pp[1024] = {};
    vector<int> pairs;
    for (int i = a; i; i &= i - 1)
      for (int j = b; j; j &= j - 1)
        if (bit(i) != bit(j))
          pp[bit(i) | bit(j)] ^= 1;
    for (int c : ma[2])
      if (pp[c])
        pairs.push_back(c);
    for (int c : ma[2]) {
      X t = 0;
      for (int p : pairs)
        t ^= q[c | p];
      B.add(t);
    }
    int shift = 0;
    U mask1 = 0, mask2 = 0;
    for (int i = 0; i < n; i++)
      if (!B.p[i]) {
        if (i < 64)
          mask1 |= 1UL << i;
        else
          mask2 |= 1UL << (i - 64);
        shift++;
      }
    int sh = __builtin_popcountll(mask1);
    // A projection can keep extra candidates but never discard an exact hit.
    if (shift > 64)
      skipped++;
    auto pack = [&](X t) {
      return __builtin_ia32_pext_di((U)t, mask1) |
             (sh >= 64 ? 0
                       : (__builtin_ia32_pext_di((U)(t >> 64), mask2) << sh));
    };
    U f = pack(B.red(h));
    U u[N] = {}, v[N] = {};
    for (int t : ma[4])
      u[t] = pack(B.red(q[t]));
    for (int t : ma[3]) {
      X x = 0;
      for (int p : pairs)
        x ^= q[t | p];
      v[t] = pack(B.red(x));
    }
    // Choose the seven nonzero elements of a 3-plane once.
    for (int c : vs) {
      U *rk = R[c], *kk = K[c];
      for (int k : ma[3]) {
        U t = 0;
        for (int i = c & ~k; i; i &= i - 1)
          t ^= u[k | bit(i)];
        rk[k] = t;
      }
      for (int k : ma[2]) {
        U t = 0;
        for (int i = c & ~k; i; i &= i - 1)
          t ^= v[k | bit(i)];
        kk[k] = t;
      }
      int ds[1024], cnt = 0;
      for (int d : vs)
        if (d > c && d < (c ^ d) && ok[c ^ d] == tested)
          ds[cnt++] = d;
      for (int l = 0; l < cnt; l++) {
        int d = ds[l];
        ct++;
        int es[1024], ec = 0;
        int p1 = bit(c), p2 = bit(d ^ ((d & p1) ? c : 0));
        for (int u = l + 1; u < cnt; u++) {
          int e = ds[u];
          if (e >= (e ^ d) || e >= (e ^ d ^ c) || ok[e ^ d] != tested ||
              ok[e ^ c ^ d] != tested)
            continue;
          // Project e to a complement of c,d. We only need the exterior 3-form.
          int er = e;
          if (er & p1)
            er ^= c;
          if (er & p2)
            er ^= d ^ ((d & p1) ? c : 0);
          es[ec++] = er | (e << 10);
        }
        if (!ec)
          continue;
        valid++;
        U ur[1024], vr[1024];
        for (int k : ma[2])
          if (!(k & (p1 | p2))) {
            U t = 0;
            for (int i = d & ~k; i; i &= i - 1)
              t ^= rk[k | bit(i)];
            ur[k] = t;
          }
        for (int k : ma[1])
          if (!(k & (p1 | p2))) {
            U t = 0;
            for (int i = d & ~k; i; i &= i - 1)
              t ^= kk[k | bit(i)];
            vr[k] = t;
          }
        for (int l0 = 0; l0 < ec; l0++) {
          int e = es[l0] >> 10, er = es[l0] & 1023;
          trip++;
          // Does h + P*c*d*e belong to c*d*e times linear forms?
          U y = f;
          for (int i = er; i; i &= i - 1)
            y ^= vr[bit(i)];
          NBase D;
          for (int k : ma[1])
            if (!(k & (p1 | p2))) {
              U t = 0;
              for (int i = er & ~k; i; i &= i - 1)
                t ^= ur[k | bit(i)];
              D.add(t);
            }
          if (D.solve(y)) {
            sol++;
            cout << a << " " << b << " " << c << " " << d << " " << e << " "
                 << shift << "\n";
          }
        }
      }
    }
  }
  cerr << tested << " tested " << ct << " valid " << valid << " trip " << trip
       << " sol " << sol << " relaxed " << skipped << endl;
}
int main(int argc, char **argv) {
  assert(argc >= 2 && argc <= 4);
  cin >> n >> h;
  while (cin >> m)
    cin >> q[m];
  for (int k = 1; k < N; k++) {
    r[k] = proj(k);
    if (pc(k) <= 5)
      ma[pc(k)].push_back(k);
  }

  if (string(argv[1]) == "planes" && argc == 2)
    planes();
  else if (string(argv[1]) == "planes" && argc == 4)
    planes(atoi(argv[2]), atoi(argv[3]));
  else if (string(argv[1]) == "check" && argc == 3)
    check(argv[2]);
  else
    return 1;
}
