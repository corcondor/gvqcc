// A positive certificate search, not a test for nonexistence.
// c++ -std=c++17 -O3 support_disk.cpp -o support_disk
// ./support_disk < cases.txt > paths.txt
// Each output line: initial triple index, then packed attachment moves
// (1000*k+100*offset+10*y+z). See proof_disk.py for independent replay.
#include <algorithm>
#include <array>
#include <iostream>
#include <unordered_set>
#include <vector>
using namespace std;
namespace {
int p, m; // dual pairs, triples
int mate(int i) { return i < 2 * p ? (i ^ 1) : i; }
struct Port {
  int label, owner;
};
struct State {
  int n = 0;
  Port a[6]{};
  int prev = -1, move = -1;
};
struct Rule {
  int y, z;
};
vector<Rule> rules[9];
vector<State> q;
unordered_set<unsigned long long> seen;

// Encode labels and a bit for equality of successive owners. Ignore the
// location of the seam and the choice of traversal direction. Even a lossy
// key could only discard opportunities: every retained state is concrete.
unsigned long long key(const State &x) {
  int n = x.n;
  unsigned long long u = 0, v = 0;
  for (int i = 0; i < n; i++) {
    u = (u << 5) + x.a[i].label + 16 * (x.a[i].owner == x.a[(i + 1) % n].owner);
    v = (v << 5) + x.a[n - 1 - i].label +
        16 * (x.a[n - 1 - i].owner == x.a[(2 * n - 2 - i) % n].owner);
  }
  auto rotate = [n](unsigned long long a) {
    return (a >> 5) | ((a & 31) << (5 * n - 5));
  };
  auto best = u;
  for (int i = 0; i < n; i++) {
    best = min(best, min(u, v));
    u = rotate(u);
    v = rotate(v);
  }
  return best | (1ULL << (5 * n));
}
bool add(const State &x) {
  if (x.n == 0) {
    vector<int> path{x.move};
    for (int j = x.prev; j >= 0; j = q[j].prev)
      path.push_back(q[j].move);
    reverse(path.begin(), path.end());
    for (size_t j = 0; j < path.size(); j++)
      cout << (j ? " " : "") << path[j];
    cout << '\n';
    return true;
  }
  if (seen.insert(key(x)).second)
    q.push_back(x);
  return false;
}
using Support = array<array<int, 3>, 5>;
bool solve(const Support &s, int width) {
  q.clear();
  seen.clear();
  for (auto &r : rules)
    r.clear();
  for (int i = 0; i < m; i++) {
    State x;
    x.n = 3;
    x.move = i;
    for (int j = 0; j < 3; j++) {
      int c = s[i][j];
      x.a[j] = {c, 0};
      int y = s[i][(j + 1) % 3], z = s[i][(j + 2) % 3];
      rules[mate(c)].push_back({y, z});
      rules[mate(c)].push_back({z, y});
    }
    add(x);
  }
  for (int t = 0; t < (int)q.size(); t++) {
    const int n = q[t].n;
    Port a[12];
    for (int i = 0; i < n; i++)
      a[i] = a[i + n] = q[t].a[i];
    // Consume a cyclic interval starting at i. Retain the other ports in
    // order and append the new ones. The fresh owner t+1 exceeds all ancestors.
    for (int i = 0; i < n; i++) {
      State z;
      z.prev = t;
      auto take = [&](int k, int y = 0, int w = 0) {
        z.move = 1000 * k + 100 * i + 10 * y + w;
        int used = k ? k : 2;
        z.n = n - used;
        copy(a + i + used, a + i + n, z.a);
        if (k == 1 || k == 2)
          z.a[z.n++] = {y, t + 1};
        if (k == 1)
          z.a[z.n++] = {w, t + 1};
        return add(z);
      };
      if (n >= 2 && a[i].owner != a[i + 1].owner &&
          mate(a[i].label) == a[i + 1].label && take(0))
        return true;
      for (auto e : rules[a[i].label]) {
        if (n < width)
          take(1, e.y, e.z);
        if (n >= 2 && mate(a[i + 1].label) == e.y) {
          take(2, e.z);
          if (n >= 3 && mate(a[i + 2].label) == e.z && take(3))
            return true;
        }
      }
    }
  }
  return false;
}
} // namespace
int main() {
  int d, count = 0, stats[7] = {};
  while (cin >> m) {
    if (!(cin >> p >> d) || m < 2 || m > 5 || p < 1 || p > 4 || d != 9)
      return 2;
    Support s{};
    for (int i = 0; i < m; i++)
      for (int &x : s[i])
        if (!(cin >> x) || x < 0 || x >= 9)
          return 2;
    int w = 4;
    while (w <= 6 && !solve(s, w))
      w++;
    if (w > 6) {
      cerr << "unresolved support on line " << count + 1 << '\n';
      return 1;
    }
    stats[w]++;
    count++;
  }
  if (!cin.eof())
    return 2;
  for (int w = 4; w <= 6; w++)
    cerr << "Width " << w << ": " << stats[w] << '\n';
  return count == 30536 ? 0 : 3;
}
