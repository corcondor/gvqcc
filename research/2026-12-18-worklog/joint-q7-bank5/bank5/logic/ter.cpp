#include <bits/stdc++.h>
using namespace std;
int main() {
  uint64_t a, b, A[60], B[60], x, y;
  int n;
  while (cin >> n >> a >> b) {
    assert(n < 40);
    for (int i = 0; i < n; i++)
      cin >> A[i] >> B[i];
    for (uint64_t i = 0; i < 1ull << n; i++) {
      if (i) {
        int j = __builtin_ctzll(i);
        a ^= A[j];
        b ^= B[j];
      }
      if (!(a & b)) {
        cout << (i ^ (i >> 1)) << endl;
        goto done;
      }
    }
    cout << -1 << endl;
  done:;
  }
}
