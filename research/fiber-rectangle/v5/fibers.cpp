// fibers.cpp -- exact fiber-size distribution of the negative-cycle-vector map
// on switching-isomorphism classes of signed complete graphs K_n.
//
// Build:  g++ -std=c++17 -O3 -march=native -o /tmp/ncv-asym-fibers fibers.cpp
// Run:    /tmp/ncv-asym-fibers NMAX [out.json]     (NMAX <= 12; default out fibers.json)
//
// Single-threaded and deterministic. No hashing without exact key equality:
// unordered_map keys are the complete canonical codes (all C(n-1,2) adjacency
// bits), so a hash is only a bucket index and equality is decided exactly.
//
// Algorithm (proof sketch in the report / fibers.json "method"):
//  * A signing of K_n is stored as neg[v] = bitmask of u with sigma_uv = -1.
//  * t_v = number of negative triangles through v: invariant under switching
//    (triangle signs are) and equivariant under vertex permutation.
//  * Class code: R = {v : t_v minimal}. For r in R switch so all edges at r are
//    positive (unique up to global switching, which changes nothing), delete r,
//    take the canonical form of the remaining graph of negative edges. The code
//    is the minimum over r in R. Two signings get equal codes iff they are
//    switching isomorphic (the graph G_r determines the class, and an
//    isomorphism+switching maps R to R and G_r to an isomorphic G_r').
//  * Generation: every class on n vertices arises by adding a vertex x to a
//    representative of the class of Sigma - v, where v has minimal t_v; switch x
//    so sigma(x,0) = +1, leaving 2^(n-2) extensions. Candidates where x does not
//    have minimal t are discarded (they are produced elsewhere). Survivors are
//    deduplicated by exact class code.
//  * Graph canonical form: equitable partition refinement + individualization,
//    minimum adjacency code over all leaves; branching over a target cell skips
//    a vertex that is a twin (N(u)\v == N(v)\u) of an already tried vertex in
//    that cell, since the transposition is an automorphism fixing the partition.
//  * Signed cycle sums c_j = sum over j-cycles of the product of signs, by
//    subset DP with the path start fixed at the lowest vertex of the subset.
//    b_j = (m_j - c_j)/2. For -Sigma, c_j(-Sigma) = (-1)^j c_j(Sigma), so the
//    DP runs once per pair {Sigma, -Sigma}.
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64;
typedef long long ll;

static const int MAXN = 12;
struct Rep { uint16_t neg[MAXN]; };

// ---------------------------------------------------------------- canon
struct Canon {
  int n; const uint16_t* adj; u64 best; bool have;
  u64 leafCode(const uint16_t* cells) {
    int ord[16]; for (int i = 0; i < n; i++) ord[i] = __builtin_ctz(cells[i]);
    u64 c = 0;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++)
      c = (c << 1) | ((adj[ord[i]] >> ord[j]) & 1);
    return c;
  }
  // refine ordered partition (cells[0..k-1], bitmasks) to equitable
  int refine(uint16_t* cells, int k) {
    bool changed = true;
    while (changed) {
      changed = false;
      for (int s = 0; s < k && !changed; s++) {
        uint16_t S = cells[s];
        for (int x = 0; x < k && !changed; x++) {
          uint16_t X = cells[x];
          if (__builtin_popcount(X) < 2) continue;
          int cnt[16]; int lo = 99, hi = -1;
          for (uint16_t m = X; m; m &= m - 1) {
            int v = __builtin_ctz(m);
            int c = __builtin_popcount(adj[v] & S); cnt[v] = c;
            lo = min(lo, c); hi = max(hi, c);
          }
          if (lo == hi) continue;
          uint16_t parts[17]; int np = 0;
          for (int c = lo; c <= hi; c++) {
            uint16_t P = 0;
            for (uint16_t m = X; m; m &= m - 1) { int v = __builtin_ctz(m); if (cnt[v] == c) P |= 1 << v; }
            if (P) parts[np++] = P;
          }
          for (int i = k - 1; i > x; i--) cells[i + np - 1] = cells[i];
          for (int i = 0; i < np; i++) cells[x + i] = parts[i];
          k += np - 1; changed = true;
        }
      }
    }
    return k;
  }
  void search(const uint16_t* in, int k) {
    uint16_t cells[16]; memcpy(cells, in, sizeof(uint16_t) * k);
    k = refine(cells, k);
    if (k == n) {
      u64 c = leafCode(cells);
      if (!have || c < best) { best = c; have = true; }
      return;
    }
    int t = 0; while (__builtin_popcount(cells[t]) < 2) t++;
    uint16_t T = cells[t], tried = 0;
    for (uint16_t m = T; m; m &= m - 1) {
      int v = __builtin_ctz(m);
      bool twin = false;
      for (uint16_t q = tried; q; q &= q - 1) {
        int u = __builtin_ctz(q);
        if ((adj[u] & ~(1u << v)) == (adj[v] & ~(1u << u))) { twin = true; break; }
      }
      if (twin) continue;
      tried |= 1 << v;
      uint16_t nc[16];
      memcpy(nc, cells, sizeof(uint16_t) * t);
      nc[t] = 1 << v; nc[t + 1] = T & ~(1 << v);
      memcpy(nc + t + 2, cells + t + 1, sizeof(uint16_t) * (k - t - 1));
      search(nc, k + 1);
    }
  }
  u64 run(int n_, const uint16_t* a) {
    n = n_; adj = a; have = false; best = 0;
    if (n <= 1) return 0;
    uint16_t cells[1] = {(uint16_t)((1u << n) - 1)};
    search(cells, 1);
    return best;
  }
};
static Canon CAN;

static inline uint16_t fullMask(int n) { return (uint16_t)((1u << n) - 1); }

static void triCounts(int n, const uint16_t* neg, int* t) {
  uint16_t F = fullMask(n);
  for (int v = 0; v < n; v++) {
    int c = 0;
    for (int i = 0; i < n; i++) if (i != v) {
      uint16_t m = (((neg[v] >> i) & 1) ? (uint16_t)~neg[v] : neg[v]) ^ neg[i];
      m &= F & ~(1u << v) & ~(1u << i);
      c += __builtin_popcount(m);
    }
    t[v] = c / 2;
  }
}

static u64 classCodeWith(int n, const uint16_t* neg, const int* t) {
  int mn = INT_MAX; for (int v = 0; v < n; v++) mn = min(mn, t[v]);
  uint16_t F = fullMask(n);
  bool have = false; u64 best = 0;
  for (int r = 0; r < n; r++) if (t[r] == mn) {
    uint16_t D = neg[r];  // vertices to switch so that edges at r become positive
    uint16_t g[16]; int k = 0;
    for (int u = 0; u < n; u++) if (u != r) {
      uint16_t row = (neg[u] ^ (((D >> u) & 1) ? (uint16_t)(F & ~D) : D)) & F & ~(1u << u) & ~(1u << r);
      // compress out bit r
      uint16_t lo = row & ((1u << r) - 1), hi = row >> (r + 1);
      g[k++] = lo | (hi << r);
    }
    u64 c = CAN.run(n - 1, g);
    if (!have || c < best) { best = c; have = true; }
  }
  return best;
}
static u64 classCode(int n, const uint16_t* neg) { int t[16]; triCounts(n, neg, t); return classCodeWith(n, neg, t); }

// ---------------------------------------------------------------- signed cycle sums
static int32_t W[1 << MAXN][16] __attribute__((aligned(64)));
static void cycleSums(int n, const uint16_t* neg, ll* c /* c[j], j<=n */) {
  int32_t Sg[16][16] __attribute__((aligned(64)));
  for (int u = 0; u < 16; u++) for (int e = 0; e < 16; e++)
    Sg[u][e] = (u < n && e < n && u != e) ? (((neg[u] >> e) & 1) ? -1 : 1) : 0;
  for (int j = 0; j <= n; j++) c[j] = 0;
  int full = 1 << n;
  for (int mask = 1; mask < full; mask++) {
    int s = __builtin_ctz(mask), pc = __builtin_popcount(mask);
    int32_t* Wm = W[mask];
    if (pc == 1) { for (int u = 0; u < 16; u++) Wm[u] = 0; Wm[s] = 1; continue; }
    for (int u = 0; u < 16; u++) {
      if (u >= n || !((mask >> u) & 1) || u == s) { Wm[u] = 0; continue; }
      const int32_t* Wp = W[mask ^ (1 << u)];
      const int32_t* su = Sg[u];
      int32_t acc = 0;
      for (int e = 0; e < 16; e++) acc += Wp[e] * su[e];
      Wm[u] = acc;
    }
    if (pc >= 3) {
      const int32_t* ss = Sg[s]; ll acc = 0;
      for (int e = 0; e < 16; e++) acc += (ll)Wm[e] * ss[e];
      c[pc] += acc;
    }
  }
  for (int j = 3; j <= n; j++) c[j] /= 2;  // each cycle traversed in both directions
}

static ll mcount(int n, int j) {  // number of j-cycles in K_n = n!/((n-j)! 2j)
  ll p = 1; for (int i = 0; i < j; i++) p *= (n - i);
  return p / (2 * j);
}

// ---------------------------------------------------------------- main
struct Result {
  int n; ll I, N; map<ll, ll> dist; ll maxFiber; double secGen, secNcv;
  vector<pair<vector<ll>, vector<vector<pair<int,int>>>>> examples;
};

static const ll OEIS[] = {0, 1, 1, 2, 3, 7, 16, 54, 243, 2038, 33120, 1182004, 87723296};

static string jsonResults(const vector<Result>& R) {
  ostringstream o;
  o << "{\n  \"description\": \"Exact fiber sizes of the negative cycle vector map on switching isomorphism classes of signed K_n (Schaefer-Zaslavsky 2019, Question in 5.5). I_n = number of classes, N_n = |NCV(K_n)| = number of distinct vectors (b_3..b_n), dist[k] = number of vectors whose fiber has exactly k classes.\",\n";
  o << "  \"oeis_A002854\": [";
  for (int n = 1; n <= 11; n++) o << (n > 1 ? ", " : "") << OEIS[n];
  o << "],\n  \"method\": \"orderly-free generation: extend each (n-1)-class rep by a vertex (2^(n-2) sign patterns), keep only if the new vertex has minimal negative-triangle count, deduplicate by exact canonical class code = min over min-triangle roots r of canonical form (refinement+individualization, twin pruning) of the negative graph after switching edges at r positive and deleting r. Signed cycle sums by subset DP; -Sigma handled by c_j(-Sigma)=(-1)^j c_j(Sigma).\",\n";
  o << "  \"orders\": [\n";
  for (size_t i = 0; i < R.size(); i++) {
    const Result& r = R[i];
    o << "    {\"n\": " << r.n << ", \"I_n\": " << r.I << ", \"I_n_matches_oeis\": " << (r.I == OEIS[r.n] ? "true" : "false")
      << ", \"N_n\": " << r.N << ", \"ratio\": " << setprecision(10) << (double)r.N / r.I
      << ", \"classes_in_nonsingleton_fibers\": ";
    ll ns = 0; for (auto& kv : r.dist) if (kv.first > 1) ns += kv.first * kv.second;
    o << ns << ", \"max_fiber\": " << r.maxFiber << ", \"fiber_size_distribution\": {";
    bool first = true;
    for (auto& kv : r.dist) { o << (first ? "" : ", ") << "\"" << kv.first << "\": " << kv.second; first = false; }
    o << "}, \"seconds_generation\": " << setprecision(4) << r.secGen << ", \"seconds_ncv\": " << r.secNcv;
    o << ", \"largest_fiber_example\": ";
    if (r.examples.empty()) o << "null";
    else {
      auto& ex = r.examples[0];
      o << "{\"b\": [";
      for (size_t j = 0; j < ex.first.size(); j++) o << (j ? ", " : "") << ex.first[j];
      o << "], \"negative_edge_sets\": [";
      for (size_t a = 0; a < ex.second.size(); a++) {
        o << (a ? ", " : "") << "[";
        for (size_t b = 0; b < ex.second[a].size(); b++) o << (b ? ", " : "") << "[" << ex.second[a][b].first << ", " << ex.second[a][b].second << "]";
        o << "]";
      }
      o << "]}";
    }
    o << "}" << (i + 1 < R.size() ? "," : "") << "\n";
  }
  o << "  ]\n}\n";
  return o.str();
}

int main(int argc, char** argv) {
  int NMAX = argc > 1 ? atoi(argv[1]) : 8;
  string out = argc > 2 ? argv[2] : "fibers.json";
  if (NMAX > MAXN) { fprintf(stderr, "NMAX <= %d\n", MAXN); return 1; }
  vector<Rep> prev(1); memset(prev[0].neg, 0, sizeof(prev[0].neg));  // n = 2: one class
  vector<Result> results;
  for (int n = 3; n <= NMAX; n++) {
    auto t0 = chrono::steady_clock::now();
    int m = n - 1;  // parent order
    uint16_t PF = fullMask(m);
    vector<Rep> cur; unordered_map<u64, int> idx; idx.reserve(OEIS[n] * 2 + 16);
    ll candidates = 0, survivors = 0;
    for (const Rep& P : prev) {
      int tp[16]; triCounts(m, P.neg, tp);
      for (uint32_t half = 0; half < (1u << (m - 1)); half++) {
        uint16_t s = (uint16_t)(half << 1);  // sigma(x,0) = +1 after switching x
        candidates++;
        int cnt[16], tx2 = 0;
        for (int i = 0; i < m; i++) {
          uint16_t mm = ((((s >> i) & 1) ? (uint16_t)~s : s) ^ P.neg[i]) & PF & ~(1u << i);
          cnt[i] = __builtin_popcount(mm); tx2 += cnt[i];
        }
        int tx = tx2 / 2, t[16]; bool ok = true;
        for (int i = 0; i < m; i++) { t[i] = tp[i] + cnt[i]; if (t[i] < tx) { ok = false; break; } }
        if (!ok) continue;
        survivors++;
        t[m] = tx;
        Rep R; memset(R.neg, 0, sizeof(R.neg));
        for (int i = 0; i < m; i++) R.neg[i] = P.neg[i] | (((s >> i) & 1) << m);
        R.neg[m] = s;
        u64 code = classCodeWith(n, R.neg, t);
        if (idx.emplace(code, (int)cur.size()).second) cur.push_back(R);
      }
    }
    auto t1 = chrono::steady_clock::now();
    ll I = cur.size();
    fprintf(stderr, "n=%d candidates=%lld survivors=%lld I_n=%lld (OEIS %lld) gen %.2fs\n", n, candidates, survivors, I, OEIS[n],
            chrono::duration<double>(t1 - t0).count());
    // NCV per class, once per {Sigma,-Sigma}
    int L = n - 2;
    vector<ll> vec((size_t)I * L); vector<char> done(I, 0);
    ll dpRuns = 0;
    uint16_t F = fullMask(n);
    for (ll i = 0; i < I; i++) {
      if (done[i]) continue;
      ll c[16]; cycleSums(n, cur[i].neg, c); dpRuns++;
      for (int j = 3; j <= n; j++) vec[i * L + j - 3] = c[j];
      done[i] = 1;
      uint16_t ng[16];
      for (int u = 0; u < n; u++) ng[u] = (uint16_t)(~cur[i].neg[u]) & F & ~(1u << u);
      auto it = idx.find(classCode(n, ng));
      if (it == idx.end()) { fprintf(stderr, "negation class missing!\n"); return 2; }
      ll k = it->second;
      if (!done[k]) { for (int j = 3; j <= n; j++) vec[k * L + j - 3] = (j & 1) ? -c[j] : c[j]; done[k] = 1; }
      else if (k != i) { fprintf(stderr, "pairing inconsistency\n"); return 3; }
    }
    // group by exact vector
    vector<ll> order(I); iota(order.begin(), order.end(), 0);
    auto less = [&](ll a, ll b) { return lexicographical_compare(&vec[a * L], &vec[a * L] + L, &vec[b * L], &vec[b * L] + L); };
    auto eq = [&](ll a, ll b) { return equal(&vec[a * L], &vec[a * L] + L, &vec[b * L]); };
    sort(order.begin(), order.end(), less);
    Result r; r.n = n; r.I = I; r.N = 0; r.maxFiber = 0;
    ll bestStart = 0;
    for (ll a = 0; a < I;) {
      ll b = a + 1; while (b < I && eq(order[a], order[b])) b++;
      r.N++; r.dist[b - a]++;
      if (b - a > r.maxFiber) { r.maxFiber = b - a; bestStart = a; }
      a = b;
    }
    if (r.maxFiber > 1) {
      vector<ll> bv; for (int j = 3; j <= n; j++) bv.push_back((mcount(n, j) - vec[order[bestStart] * L + j - 3]) / 2);
      vector<vector<pair<int,int>>> sets;
      for (ll q = bestStart; q < bestStart + r.maxFiber; q++) {
        vector<pair<int,int>> es; const Rep& R = cur[order[q]];
        for (int u = 0; u < n; u++) for (int v = u + 1; v < n; v++) if ((R.neg[u] >> v) & 1) es.push_back({u, v});
        sets.push_back(es);
      }
      r.examples.push_back({bv, sets});
    }
    auto t2 = chrono::steady_clock::now();
    r.secGen = chrono::duration<double>(t1 - t0).count();
    r.secNcv = chrono::duration<double>(t2 - t1).count();
    fprintf(stderr, "n=%d N_n=%lld ratio=%.6f maxFiber=%lld dpRuns=%lld ncv %.2fs\n", n, r.N, (double)r.N / I, r.maxFiber, dpRuns, r.secNcv);
    results.push_back(r);
    { ofstream f(out); f << jsonResults(results); }
    if (n < NMAX) prev.swap(cur);
  }
  return 0;
}
