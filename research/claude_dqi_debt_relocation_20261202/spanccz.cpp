// spanccz (own tool, w_push34): CCZ gates that are free: CCZ(x,y,z) = CZ(x,y) if x&y => z; if x&y is a XOR of
// values held on qubits, CCZ(x,y,z) is the product of CZ(s,z) over the span members.
// CCX(a,b,t): is a&b (on executed lanes) in the GF(2) span of {1} and all qubit columns except t?
// CSWAP(c,x,y): is c&(x^y) in the span of {1} and all columns except x,y?  Then the paid gate is a few CNOTs.
// Sampled on 4096 valid lanes (rank <= 901 << lanes); candidates need confirmation on many more lanes.
// usage: spanred circuit.kmb antilog.txt weights.txt nthreads out.tsv
#include "kmbm.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cinttypes>
#include <mutex>
#include <thread>

static const int W = 64, LANES = 64 * W, MINEX = 1600;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };
struct Hit { u64 op; u8 kind; float ex; int size; std::vector<u32> comb; };

struct Basis {
  int n = 0; std::vector<u64> v, c; std::vector<int> pb;
  void init(int cap) { v.resize((size_t)cap * W); c.resize((size_t)cap * 16); pb.resize(cap); }
};

int main(int argc, char** argv) {
  if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq;
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[3], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  const int NT = atoi(argv[4]);
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  std::vector<u64> syn(sq.size() * (size_t)W), mk(eb.size() * (size_t)W);
  { Rng g{mix(0x5EED2027ULL)};
    for (auto& v : mk) v = g.next();
    std::vector<u32> pos; std::vector<u8> used(4095, 0);
    for (int s = 0; s < LANES; s++) {
      int k; { const double u = (g.next() >> 11) * (1.0 / 9007199254740992.0); k = 0; while (k + 1 < (int)cdf.size() && u > cdf[k]) k++; }
      const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
      pos.clear();
      while ((int)pos.size() < k) { const u32 p = g.below(4095); if (!used[p]) { used[p] = 1; pos.push_back(p); } }
      u32 S[70] = {0};
      for (u32 p : pos) { used[p] = 0; const u32 v = 1 + g.below(4095); u32 e = (lg[v] + p) % 4095; for (int i = 0; i < 70; i++) { S[i] ^= alog[e]; e += p; if (e >= 4095) e -= 4095; } }
      for (int i = 0; i < 70; i++) for (int bb = 0; bb < 12; bb++) if ((S[i] >> bb) & 1) syn[(size_t)(i * 12 + bb) * W + w] |= bit;
    } }
  size_t npaid = 0; { KDec d(K); KOp o; while (d.next(o)) if (o.base == OP_CCZ) npaid++; }
  std::atomic<u64> nImp{0}; std::atomic<u64> impMilli{0};
  printf("CCZ gates %zu, setup %.0f s\n", npaid, now() - t0); fflush(stdout);
  std::mutex mu; std::vector<Hit> hits; std::atomic<u64> nZero{0}, nTested{0}, nSkip{0};
  auto worker = [&](int tid) {
    std::vector<u64> q((size_t)NQ * W, 0), b((size_t)(K.nb + 16) * W, 0);
    for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
    for (size_t k = 0; k < eb.size(); k++) memcpy(&b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
    u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
    std::vector<std::vector<u64>> stk;
    Basis B; B.init(NQ + 2);
    std::vector<int> order;
    KDec d(K); KOp o; size_t gi = 0; double last = now();
    auto bp = [&](u32 bb) { return &b[(size_t)bb * W]; };
    auto query = [&](const u64* v0, u32 x1, u32 x2, const u64* m, bool track, std::vector<u32>* out) -> bool {
      B.n = 0;
      u64 v[W], c[16], tv[W], tc[16];
      auto insert = [&](const u64* col, int id) {
        for (int k = 0; k < W; k++) tv[k] = col ? col[k] & m[k] : m[k];
        if (track) { memset(tc, 0, sizeof tc); tc[id >> 6] |= 1ULL << (id & 63); }
        for (int j = 0; j < B.n; j++) if ((tv[B.pb[j] >> 6] >> (B.pb[j] & 63)) & 1) {
          const u64* bv = &B.v[(size_t)j * W]; for (int k = 0; k < W; k++) tv[k] ^= bv[k];
          if (track) { const u64* bc = &B.c[(size_t)j * 16]; for (int k = 0; k < 16; k++) tc[k] ^= bc[k]; } }
        for (int k = 0; k < W; k++) if (tv[k]) {
          B.pb[B.n] = k * 64 + __builtin_ctzll(tv[k]); memcpy(&B.v[(size_t)B.n * W], tv, 8 * W); if (track) memcpy(&B.c[(size_t)B.n * 16], tc, 128); B.n++; return; } };
      insert(nullptr, NQ);
      for (u32 j = 0; j < NQ; j++) {
        if (j == x1 || j == x2) continue;
        const u64* col = &q[(size_t)j * W];
        u64 any = 0; for (int k = 0; k < W; k++) any |= col[k] & m[k];
        if (any) insert(col, (int)j);
      }
      memcpy(v, v0, 8 * W); memset(c, 0, sizeof c);
      for (int j = 0; j < B.n; j++) if ((v[B.pb[j] >> 6] >> (B.pb[j] & 63)) & 1) {
        const u64* bv = &B.v[(size_t)j * W]; for (int k = 0; k < W; k++) v[k] ^= bv[k];
        if (track) { const u64* bc = &B.c[(size_t)j * 16]; for (int k = 0; k < 16; k++) c[k] ^= bc[k]; } }
      for (int k = 0; k < W; k++) if (v[k]) return false;
      if (track && out) for (u32 j = 0; j <= NQ; j++) if ((c[j >> 6] >> (j & 63)) & 1) out->push_back(j);
      return true; };
    while (d.next(o)) {
      const u64 i = d.i - 1;
      if (o.base == OP_POP) {
        if (o.op & 128) { stk.emplace_back(top, top + W); const u64* bb = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= bb[k] ^ inv; }
        else if (!stk.empty()) { memcpy(top, stk.back().data(), 8 * W); stk.pop_back(); }
        continue;
      }
      if (o.hascond) { const u64* bb = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (bb[k] ^ inv); }
      else memcpy(cm, top, 8 * W);
      u64* a = o.nq >= 1 ? &q[(size_t)o.q[0] * W] : nullptr;
      u64* c1 = o.nq >= 2 ? &q[(size_t)o.q[1] * W] : nullptr;
      u64* c2 = o.nq >= 3 ? &q[(size_t)o.q[2] * W] : nullptr;
      if (o.base == OP_CCZ) {
        if (gi % NT == (size_t)tid) {
          int ex = 0; for (int k = 0; k < W; k++) ex += __builtin_popcountll(cm[k]);
          if (ex < MINEX) nSkip++;
          else {
            nTested++;
            const u64* col3[3] = {a, c1, c2};
            u64 abc = 0; for (int k = 0; k < W; k++) abc |= a[k] & c1[k] & c2[k] & cm[k];
            if (!abc) nZero++;
            int imp = -1;
            for (int r = 0; r < 3 && imp < 0; r++) {
              const u64 *x = col3[(r + 1) % 3], *y = col3[(r + 2) % 3], *z = col3[r];
              u64 bad = 0; for (int k = 0; k < W; k++) bad |= x[k] & y[k] & ~z[k] & cm[k];
              if (!bad) imp = r;
            }
            if (imp >= 0) {
              nImp++; impMilli += (u64)(1000.0 * ex / LANES);
              std::lock_guard<std::mutex> lk(mu);
              hits.push_back({i, 2, (float)ex / LANES, 0, std::vector<u32>{o.q[(imp + 1) % 3], o.q[(imp + 2) % 3]}});
            } else for (int r = 0; r < 3; r++) {
              u64 v[W]; u64 any = 0; for (int k = 0; k < W; k++) { v[k] = col3[(r + 1) % 3][k] & col3[(r + 2) % 3][k] & cm[k]; any |= v[k]; }
              if (!any) continue;
              if (query(v, NQ + 5, NQ + 5, cm, false, nullptr)) {
                std::vector<u32> comb; query(v, NQ + 5, NQ + 5, cm, true, &comb);
                comb.insert(comb.begin(), o.q[r]);
                std::lock_guard<std::mutex> lk(mu); hits.push_back({i, 3, (float)ex / LANES, (int)comb.size() - 1, comb});
                break;
              }
            }
          }
          if (tid == 0 && now() - last > 60) { last = now(); printf("  gate %zu / %zu (%.0f s), hits so far %zu\n", gi, npaid, now() - t0, hits.size()); fflush(stdout); }
        }
        gi++;
      }
      switch (o.base) {
        case OP_CCX: for (int k = 0; k < W; k++) c2[k] ^= a[k] & c1[k] & cm[k]; break;
        case OP_CCZ: break;
        case OP_CSWAP: for (int k = 0; k < W; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= y; c2[k] ^= y; } break;
        case OP_CX: for (int k = 0; k < W; k++) c1[k] ^= a[k] & cm[k]; break;
        case OP_CZ: break;
        case OP_SWAP: for (int k = 0; k < W; k++) { const u64 y = (a[k] ^ c1[k]) & cm[k]; a[k] ^= y; c1[k] ^= y; } break;
        case OP_Z: break;
        case OP_X: for (int k = 0; k < W; k++) a[k] ^= cm[k]; break;
        case OP_R: for (int k = 0; k < W; k++) a[k] &= ~cm[k]; break;
        case OP_NEG: break;
        case OP_BS0: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] &= ~cm[k]; } break;
        case OP_BS1: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] |= cm[k]; } break;
        case OP_BINV: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] ^= cm[k]; } break;
        case OP_HMR: {
          const u64 base = mix(0xC0FFEE) + i * 0xD1B54A32D192ED03ULL; u64* bb = bp(o.bit);
          for (int k = 0; k < W; k++) { const u64 r = mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (r & cm[k]); }
        } break;
        default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
      }
    }
  };
  std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(worker, t);
  for (auto& t : th) t.join();
  std::sort(hits.begin(), hits.end(), [](const Hit& x, const Hit& y) { return x.op < y.op; });
  double s = 0, s1 = 0, sk[5] = {0}; size_t n1 = 0;
  for (auto& h : hits) { s += h.ex; if (h.size <= 1) { n1++; s1 += h.ex; } sk[h.size <= 1 ? 0 : h.size <= 4 ? 1 : h.size <= 16 ? 2 : h.size <= 64 ? 3 : 4] += h.ex; }
  printf("tested %" PRIu64 ", zero product on these lanes %" PRIu64 ", skipped (executed < %d lanes) %" PRIu64 "\n", nTested.load(), nZero.load(), MINEX, nSkip.load());
  printf("CCZ reducible: %zu, executed paid %.1f  (implication type %" PRIu64 " with %.1f)\n", hits.size(), s, nImp.load(), impMilli.load() / 1000.0);
  printf("by combination size: <=1 %.1f, 2..4 %.1f, 5..16 %.1f, 17..64 %.1f, >64 %.1f   (%.0f s)\n", sk[0], sk[1], sk[2], sk[3], sk[4], now() - t0);
  FILE* out = fopen(argv[5], "w");
  for (auto& h : hits) { fprintf(out, "%" PRIu64 " %s %.4f %d", h.op, h.kind == 2 ? "IMP" : "SPAN", h.ex, h.size); for (u32 j : h.comb) fprintf(out, " %u", j); fprintf(out, "\n"); }
  fclose(out);
  return 0;
}
