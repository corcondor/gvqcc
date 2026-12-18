#include <bits/stdc++.h>
using namespace std;
using W = uint64_t;
int main() {
  W a[30], b[30];
  for (int i = 0; i < 30; i++)
    cin >> a[i] >> b[i];
  W u = 0, v = 0;
  int mn = 90;
  vector<tuple<int, W, W, int>> saved;
  for (int i = 1; i < 1 << 30; i++) {
    int j = __builtin_ctz(i);
    u ^= a[j];
    v ^= b[j];
    int r = __builtin_popcountll(u) + __builtin_popcountll(v);
    if (r <= 13)
      saved.emplace_back(r, u, v, i ^ (i >> 1));
    mn = min(mn, r);
  }
  cerr << "n " << saved.size() << " mn " << mn << endl;
  sort(saved.begin(), saved.end());
  for (auto [r, x, y, z] : saved)
    cout << r << " " << x << " " << y << " " << z << endl;
}
