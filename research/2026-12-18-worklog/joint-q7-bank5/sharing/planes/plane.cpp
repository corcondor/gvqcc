#include <bits/stdc++.h>
using namespace std;
using Q = array<uint64_t, 4>;
const int N = 1 << 14;
Q T[8][N], B[256], goal;
int seen[256], tick = 0;
long long cnt[8];
int cap = 300000;
vector<int> mon[8];
inline void add(Q &x, const Q &y) {
  for (int i = 0; i < 4; i++)
    x[i] ^= y[i];
}
inline bool elim(Q x, bool put) {
  for (int i = 0; i < 4; i++)
    while (x[i]) {
      int j = 64 * i + __builtin_ctzll(x[i]);
      if (seen[j] != tick) {
        if (put) {
          seen[j] = tick;
          B[j] = x;
        }
        return false;
      }
      add(x, B[j]);
    }
  return true;
}
int search(int h, int pv) {
  if (h == 7)
    return 1;
  for (int p = pv ? (2 << (31 - __builtin_clz(pv))) : 1; p < (1 << (8 + h));
       p++)
    if (!(pv & p)) {
      if (++cnt[h] > cap)
        return 2;
      int root = 1 << (31 - __builtin_clz(p)), pivot = pv | root;
      tick++;
      for (int m : mon[6 - h])
        if (!(m & pivot)) {
          Q y{};
          for (int z = p & ~m; z; z &= z - 1)
            add(y, T[h][m | (z & -z)]);
          T[h + 1][m] = y;
          elim(y, true);
        }
      if (elim(goal, false)) {
        int x = search(h + 1, pivot);
        if (x)
          return x;
      }
    }
  return 0;
}
int main() {
  for (int i = 0; i < N; i++)
    if (__builtin_popcount(i) < 8)
      mon[__builtin_popcount(i)].push_back(i);
  int k;
  while (cin >> k) {
    for (auto &v : goal)
      cin >> v;
    for (int m : mon[7])
      for (auto &v : T[0][m])
        cin >> v;
    fill(cnt, cnt + 8, 0);
    int r = search(0, 0);
    cout << k << " " << r;
    for (int i = 0; i < 7; i++)
      cout << " " << cnt[i];
    cout << endl;
  }
}
