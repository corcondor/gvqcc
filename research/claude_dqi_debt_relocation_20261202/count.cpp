// count (own tool, w_push34): on many valid inputs, count how often a measured value breaks its relocation identity
// "v(h) == const XOR wires at t", or (t = 0) how often v(h) == 1.
// usage: count in.kmb antilog.txt weights.txt seconds nthreads "h t const n q.." ...
#include "kmbm.h"
#include <thread>
#include <atomic>
#include <mutex>
#include <chrono>
#include <cinttypes>
#include <algorithm>

static const int W = 64, LANES = 64 * W;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };
struct Chk { u64 h, t; int cst; std::vector<u32> w; };

int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  Kmb P; P.load(argv[1]);
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  if (alog.size() != 4095) return 2;
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[3], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  const double budget = atof(argv[4]); const int NT = atoi(argv[5]);
  std::vector<Chk> C;
  for (int a = 6; a < argc; a++) {
    Chk c; int n, used; const char* s = argv[a];
    if (sscanf(s, "%" SCNu64 " %" SCNu64 " %d %d%n", &c.h, &c.t, &c.cst, &n, &used) != 4) return 2;
    s += used; for (int i = 0; i < n; i++) { u32 q; int u; if (sscanf(s, "%u%n", &q, &u) != 1) return 2; c.w.push_back(q); s += u; }
    C.push_back(c);
  }
  std::vector<u32> sq, eb;
  for (int i = 0; P.regs.count("S" + std::to_string(i)); i++) for (u32 id : P.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; P.regs.count("E" + std::to_string(j)); j++) for (u32 id : P.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  u64 stop = 0; for (auto& c : C) stop = std::max(stop, std::max(c.h + 1, c.t));
  std::vector<u64> cnt(C.size(), 0), cntW(C.size() * 36, 0); u64 lanes = 0; std::vector<u64> perW(36, 0);
  std::atomic<u64> nextPass{0}; std::mutex mu; double lastLog = now();
  auto worker = [&]() {
    std::vector<u64> q, bits, syn((size_t)sq.size() * W), mk((size_t)eb.size() * W);
    std::vector<int> wt(LANES);
    for (;;) {
      if (now() - t0 > budget) break;
      const u64 pass = nextPass++;
      Rng g{mix(0xC0017ULL + pass * 0x100000001B3ULL)};
      for (auto& v : mk) v = g.next();
      std::fill(syn.begin(), syn.end(), 0);
      std::vector<u32> pos; std::vector<u8> used(4095, 0);
      for (int s = 0; s < LANES; s++) {
        const double u = (g.next() >> 11) * (1.0 / 9007199254740992.0); int k = 0; while (k + 1 < (int)cdf.size() && u > cdf[k]) k++;
        wt[s] = k; const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
        pos.clear(); while ((int)pos.size() < k) { const u32 p = g.below(4095); if (!used[p]) { used[p] = 1; pos.push_back(p); } }
        u32 S[70] = {0};
        for (u32 p : pos) { used[p] = 0; const u32 v = 1 + g.below(4095); u32 e = (lg[v] + p) % 4095; for (int i = 0; i < 70; i++) { S[i] ^= alog[e]; e += p; if (e >= 4095) e -= 4095; } }
        for (int i = 0; i < 70; i++) for (int bb = 0; bb < 12; bb++) if ((S[i] >> bb) & 1) syn[(size_t)(i * 12 + bb) * W + w] |= bit;
      }
      q.assign((size_t)P.nq * W, 0); bits.assign((size_t)(P.nb + 16) * W, 0);
      for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
      for (size_t k = 0; k < eb.size(); k++) memcpy(&bits[(size_t)eb[k] * W], &mk[k * W], 8 * W);
      std::vector<u64> latch(C.size() * W, 0), viol(C.size() * W, 0);
      u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
      std::vector<std::vector<u64>> stk;
      KDec d(P); KOp o;
      auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
      while (d.next(o)) {
        const u64 i = d.i - 1;
        for (size_t c = 0; c < C.size(); c++) if (C[c].t && i == C[c].t) for (int k = 0; k < W; k++) { u64 x = latch[c * W + k] ^ (C[c].cst ? ~0ULL : 0); for (u32 w : C[c].w) x ^= q[(size_t)w * W + k]; viol[c * W + k] = x; }
        if (i >= stop) break;
        if (o.base == OP_POP) {
          if (o.op & 128) { stk.emplace_back(top, top + W); const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= b[k] ^ inv; }
          else if (!stk.empty()) { memcpy(top, stk.back().data(), 8 * W); stk.pop_back(); }
          continue;
        }
        if (o.hascond) { const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (b[k] ^ inv); }
        else memcpy(cm, top, 8 * W);
        u64* a = o.nq >= 1 ? &q[(size_t)o.q[0] * W] : nullptr;
        u64* c1 = o.nq >= 2 ? &q[(size_t)o.q[1] * W] : nullptr;
        u64* c2 = o.nq >= 3 ? &q[(size_t)o.q[2] * W] : nullptr;
        switch (o.base) {
          case OP_CCX: for (int k = 0; k < W; k++) c2[k] ^= a[k] & c1[k] & cm[k]; break;
          case OP_CCZ: case OP_CZ: case OP_Z: case OP_NEG: break;
          case OP_CSWAP: for (int k = 0; k < W; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= y; c2[k] ^= y; } break;
          case OP_CX: for (int k = 0; k < W; k++) c1[k] ^= a[k] & cm[k]; break;
          case OP_SWAP: for (int k = 0; k < W; k++) { const u64 y = (a[k] ^ c1[k]) & cm[k]; a[k] ^= y; c1[k] ^= y; } break;
          case OP_X: for (int k = 0; k < W; k++) a[k] ^= cm[k]; break;
          case OP_R: for (int k = 0; k < W; k++) a[k] &= ~cm[k]; break;
          case OP_BS0: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] &= ~cm[k]; } break;
          case OP_BS1: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] |= cm[k]; } break;
          case OP_BINV: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] ^= cm[k]; } break;
          case OP_HMR: {
            for (size_t c = 0; c < C.size(); c++) if (i == C[c].h) memcpy(&latch[c * W], a, 8 * W);
            u64* b = bp(o.bit); const u64 base = mix(0x5ca1ab1eULL ^ (pass * 0x2545F4914F6CDD1DULL)) + i * 0xD1B54A32D192ED03ULL;
            for (int k = 0; k < W; k++) { const u64 r = mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); a[k] &= ~cm[k]; b[k] = (b[k] & ~cm[k]) | (r & cm[k]); }
          } break;
          default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
        }
      }
      std::lock_guard<std::mutex> lk(mu);
      lanes += LANES; for (int s = 0; s < LANES; s++) perW[wt[s]]++;
      for (size_t c = 0; c < C.size(); c++) {
        const u64* x = C[c].t ? &viol[c * W] : &latch[c * W];
        for (int k = 0; k < W; k++) { u64 m = x[k]; cnt[c] += __builtin_popcountll(m); while (m) { const int bpos = __builtin_ctzll(m); m &= m - 1; cntW[c * 36 + wt[64 * k + bpos]]++; } }
      }
      if (now() - lastLog > 120) {
        lastLog = now(); printf("[%.0fs] shots %" PRIu64, now() - t0, lanes); for (size_t c = 0; c < C.size(); c++) printf("  check%zu %" PRIu64, c, cnt[c]); printf("\n"); fflush(stdout);
      }
    }
  };
  std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(worker);
  for (auto& t : th) t.join();
  printf("FINAL shots %" PRIu64 "\n", lanes);
  for (size_t c = 0; c < C.size(); c++) {
    printf("check%zu h %" PRIu64 " t %" PRIu64 ": %" PRIu64 " (rate %.3g) by weight:", c, C[c].h, C[c].t, cnt[c], (double)cnt[c] / lanes);
    for (int w = 0; w < 36; w++) if (cntW[c * 36 + w]) printf(" w%d:%" PRIu64 "/%" PRIu64, w, cntW[c * 36 + w], perW[w]);
    printf("\n");
  }
  return 0;
}
