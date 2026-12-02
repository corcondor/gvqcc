// confirm (own tool, w_push34): test listed rewrites on millions of valid inputs (input model of pairsim2).
// list lines: "<op> L w1 w2 ..."  CCX product equals XOR of those wires (wire index nq = constant 1)
//             "<op> A" / "<op> B"  product equals first / second control
// usage: confirm circuit.kmb antilog.txt weights.txt list.txt seconds nthreads out.tsv
#include "kmbm.h"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cinttypes>
#include <mutex>
#include <thread>

static const int W = 64, LANES = 64 * W;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };
struct H { u64 op; char t; std::vector<u32> comb; };

int main(int argc, char** argv) {
  if (argc < 8) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq;
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[3], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  std::vector<H> hs;
  { FILE* f = fopen(argv[4], "r"); static char line[1 << 16];
    while (fgets(line, sizeof line, f)) { char* e = nullptr; const u64 i = strtoull(line, &e, 10); if (e == line) continue; while (*e == ' ') e++; H h{i, *e, {}}; e++;
      for (;;) { char* n = nullptr; const unsigned long v = strtoul(e, &n, 10); if (n == e) break; h.comb.push_back((u32)v); e = n; }
      hs.push_back(h); }
    fclose(f); }
  std::sort(hs.begin(), hs.end(), [](const H& a, const H& b) { return a.op < b.op; });
  const double budget = atof(argv[5]); const int NT = atoi(argv[6]);
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  const u64 lastOp = hs.empty() ? 0 : hs.back().op;
  printf("hits %zu, last op %" PRIu64 "\n", hs.size(), lastOp); fflush(stdout);
  std::vector<u64> bad[2], exec_(hs.size(), 0);
  bad[0].assign(hs.size(), 0); bad[1].assign(hs.size(), 0);
  std::vector<u8> ctlOnly(hs.size(), 0), kinds(hs.size(), 0);
  std::atomic<u64> nextPass{0}; std::mutex mu; u64 lanes[2] = {0, 0};
  auto worker = [&]() {
    std::vector<u64> q, b;
    std::vector<u64> syn(sq.size() * (size_t)W), mk(eb.size() * (size_t)W);
    for (;;) {
      const u64 pass = nextPass++;
      if (pass > 1 && now() - t0 > budget) break;
      Rng g{mix(0x77C0FFEEULL + pass * 0x100000001B3ULL)};
      for (auto& v : mk) v = g.next();
      std::fill(syn.begin(), syn.end(), 0);
      std::vector<u32> pos; std::vector<u8> used(4095, 0);
      for (int s = 0; s < LANES; s++) {
        int k;
        if (pass & 1) k = 18 + (int)g.below(18);
        else { const double u = (g.next() >> 11) * (1.0 / 9007199254740992.0); k = 0; while (k + 1 < (int)cdf.size() && u > cdf[k]) k++; }
        const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
        pos.clear();
        while ((int)pos.size() < k) { const u32 p = g.below(4095); if (!used[p]) { used[p] = 1; pos.push_back(p); } }
        u32 S[70] = {0};
        for (u32 p : pos) { used[p] = 0; const u32 v = 1 + g.below(4095); u32 e = (lg[v] + p) % 4095; for (int i = 0; i < 70; i++) { S[i] ^= alog[e]; e += p; if (e >= 4095) e -= 4095; } }
        for (int i = 0; i < 70; i++) for (int bb = 0; bb < 12; bb++) if ((S[i] >> bb) & 1) syn[(size_t)(i * 12 + bb) * W + w] |= bit;
      }
      q.assign((size_t)NQ * W, 0); b.assign((size_t)(K.nb + 16) * W, 0);
      for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
      for (size_t k = 0; k < eb.size(); k++) memcpy(&b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
      u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
      std::vector<std::vector<u64>> stk;
      KDec d(K); KOp o; size_t hi = 0;
      std::vector<u64> lb(hs.size(), 0), le(hs.size(), 0);
      auto bp = [&](u32 bb) { return &b[(size_t)bb * W]; };
      while (hi < hs.size() && d.next(o)) {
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
        while (hi < hs.size() && hs[hi].op == i) {
          const H& h = hs[hi];
          u64 diff = 0; u64 ex = 0;
          if (h.t == 'I') {  // CCZ with operands x, y listed: x & y implies the third operand
            if (o.base != OP_CCZ || h.comb.size() != 2) { fprintf(stderr, "op %" PRIu64 " does not fit an I entry\n", i); exit(3); }
            int zi = -1, seen = 0;
            for (int r = 0; r < 3; r++) { if (o.q[r] == h.comb[0] || o.q[r] == h.comb[1]) seen++; else zi = r; }
            if (seen != 2 || zi < 0) { fprintf(stderr, "op %" PRIu64 ": operands do not match\n", i); exit(3); }
            const u64* x = &q[(size_t)h.comb[0] * W]; const u64* y = &q[(size_t)h.comb[1] * W]; const u64* z = &q[(size_t)o.q[zi] * W];
            for (int k = 0; k < W; k++) { diff += __builtin_popcountll(x[k] & y[k] & ~z[k] & cm[k]); ex += __builtin_popcountll(cm[k]); }
          } else {
            if (o.base != OP_CCX) { fprintf(stderr, "op %" PRIu64 " is not a CCX\n", i); exit(3); }
            for (int k = 0; k < W; k++) {
              u64 want = 0;
              if (h.t == 'A') want = a[k]; else if (h.t == 'B') want = c1[k];
              else for (u32 w : h.comb) want ^= w < NQ ? q[(size_t)w * W + k] : ~0ULL;
              diff += __builtin_popcountll(((a[k] & c1[k]) ^ want) & cm[k]);
              ex += __builtin_popcountll(cm[k]);
            }
          }
          lb[hi] += diff; le[hi] += ex;
          if (pass == 0) {
            bool only = h.t != 'L';
            if (!only) { only = true; for (u32 w : h.comb) if (w != o.q[0] && w != o.q[1]) only = false; }
            ctlOnly[hi] = only;
          }
          hi++;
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
            const u64 base = mix(0xC0FFEE ^ (pass * 0x2545F4914F6CDD1DULL)) + i * 0xD1B54A32D192ED03ULL; u64* bb = bp(o.bit);
            for (int k = 0; k < W; k++) { const u64 r = mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (r & cm[k]); }
          } break;
          default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
        }
      }
      std::lock_guard<std::mutex> lk(mu);
      lanes[pass & 1] += LANES;
      for (size_t k = 0; k < hs.size(); k++) { bad[pass & 1][k] += lb[k]; exec_[k] += le[k]; }
      if (pass % 40 == 0) { size_t good = 0; for (size_t k = 0; k < hs.size(); k++) good += !bad[0][k] && !bad[1][k]; printf("  pass %" PRIu64 ", lanes %" PRIu64 "+%" PRIu64 ", still exact %zu\n", pass, lanes[0], lanes[1], good); fflush(stdout); }
    }
  };
  std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(worker);
  for (auto& t : th) t.join();
  const double L = (double)lanes[0] + (double)lanes[1];
  size_t good = 0, goodCtl = 0; double gain = 0, gainCtl = 0, goodOff = 0, gainOff = 0;
  FILE* out = fopen(argv[7], "w");
  for (size_t k = 0; k < hs.size(); k++) {
    const double ex = exec_[k] / L;
    if (!bad[0][k] && !bad[1][k]) { good++; gain += ex; if (ctlOnly[k]) { goodCtl++; gainCtl += ex; } }
    if (!bad[0][k]) { goodOff += 1; gainOff += ex; }
    fprintf(out, "%" PRIu64 " %c ex %.4f bad_official %" PRIu64 " bad_uniform %" PRIu64 " ctlonly %d", hs[k].op, hs[k].t, ex, bad[0][k], bad[1][k], ctlOnly[k]);
    for (u32 w : hs[k].comb) fprintf(out, " %u", w);
    fprintf(out, "\n");
  }
  fclose(out);
  printf("lanes official %" PRIu64 " uniform %" PRIu64 "\n", lanes[0], lanes[1]);
  printf("exact on all lanes: %zu gates, executed paid %.2f (of which control-only %zu, %.2f)\n", good, gain, goodCtl, gainCtl);
  printf("exact on official-weight lanes only: %.0f gates, %.2f  (%.0f s)\n", goodOff, gainOff, now() - t0);
  return 0;
}
