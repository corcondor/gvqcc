// resid (own tool, w_push34): why does the relocation break?  Runs the CHILD circuit on the same inputs twice (all other
// outcomes 0, and random outcomes) and compares the measured value v and the four wires at the correction point.
// usage: resid child.kmb antilog.txt weights.txt npass
#include "kmbm.h"
#include <cinttypes>
#include <cmath>
#include <algorithm>

static const int W = 64, LANES = 64 * W;
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };
struct Out { std::vector<u64> v, w[4], all; u64 tcorr = 0; };

int main(int argc, char** argv) {
  if (argc < 5) return 1;
  Kmb C; C.load(argv[1]);
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[3], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  const int npass = atoi(argv[4]);
  const u32 NQ = C.nq, nb = C.nb - 1; const u32 WIRES[4] = {418, 479, 509, 661};
  std::vector<u32> sq, eb;
  for (int i = 0; C.regs.count("S" + std::to_string(i)); i++) for (u32 id : C.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; C.regs.count("E" + std::to_string(j)); j++) for (u32 id : C.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  // locate the correction point: first NEG conditioned on the new bit
  u64 tc = 0; { KDec d(C); KOp o; while (d.next(o)) if (o.base == OP_NEG && o.hascond && (o.cond & 0x7fffffffu) == nb) { tc = d.i - 1; break; } }
  printf("child ops %" PRIu64 ", new bit %u, correction point at child op %" PRIu64 "\n", C.nops, nb, tc);
  fflush(stdout);
  u64 totalLanes = 0, vDiff = 0, lDiff = 0, rZero = 0, rRand = 0, wiresDiffMax = 0, anyWireDiffLanes = 0;
  std::vector<u64> rByW(36, 0), nByW(36, 0), wiresChanged(NQ, 0);
  for (int pass = 0; pass < npass; pass++) {
    Rng g{mix(0xAB1E5ULL + pass * 0x100000001B3ULL)};
    std::vector<u64> syn((size_t)sq.size() * W, 0), mk((size_t)eb.size() * W); for (auto& v : mk) v = g.next();
    std::vector<int> wt(LANES); std::vector<u32> pos; std::vector<u8> used(4095, 0);
    for (int s = 0; s < LANES; s++) {
      int k; if (pass & 1) k = 18 + (int)g.below(18); else { const double u = (g.next() >> 11) * (1.0 / 9007199254740992.0); k = 0; while (k + 1 < (int)cdf.size() && u > cdf[k]) k++; }
      wt[s] = k; const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
      pos.clear(); while ((int)pos.size() < k) { const u32 p = g.below(4095); if (!used[p]) { used[p] = 1; pos.push_back(p); } }
      u32 S[70] = {0};
      for (u32 p : pos) { used[p] = 0; const u32 v = 1 + g.below(4095); u32 e = (lg[v] + p) % 4095; for (int i = 0; i < 70; i++) { S[i] ^= alog[e]; e += p; if (e >= 4095) e -= 4095; } }
      for (int i = 0; i < 70; i++) for (int bb = 0; bb < 12; bb++) if ((S[i] >> bb) & 1) syn[(size_t)(i * 12 + bb) * W + w] |= bit;
    }
    Out o2[2];
    for (int mode = 0; mode < 2; mode++) {  // 0: all outcomes 0, 1: random
      std::vector<u64> q((size_t)NQ * W, 0), bits((size_t)(C.nb + 16) * W, 0), top(W, ~0ULL), cm(W), latch(W, 0);
      for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
      for (size_t k = 0; k < eb.size(); k++) memcpy(&bits[(size_t)eb[k] * W], &mk[k * W], 8 * W);
      std::vector<std::vector<u64>> stk;
      KDec d(C); KOp o; Out& R = o2[mode];
      auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
      while (d.next(o)) {
        const u64 i = d.i - 1;
        if (i == tc) { R.v = latch; for (int t = 0; t < 4; t++) R.w[t].assign(&q[(size_t)WIRES[t] * W], &q[(size_t)WIRES[t] * W] + W); R.all = q; break; }
        if (o.base == OP_POP) {
          if (o.op & 128) { stk.push_back(top); const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= b[k] ^ inv; }
          else if (!stk.empty()) { top = stk.back(); stk.pop_back(); }
          continue;
        }
        if (o.hascond) { const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (b[k] ^ inv); }
        else cm = top;
        u64* a = &q[(size_t)o.q[0] * W]; u64* c1 = &q[(size_t)o.q[1] * W]; u64* c2 = &q[(size_t)o.q[2] * W]; u64* bb = bp(o.bit);
        switch (o.base) {
          case OP_CCX: for (int k = 0; k < W; k++) c2[k] ^= a[k] & c1[k] & cm[k]; break;
          case OP_CCZ: case OP_CZ: case OP_Z: case OP_NEG: break;
          case OP_CSWAP: for (int k = 0; k < W; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= y; c2[k] ^= y; } break;
          case OP_CX: for (int k = 0; k < W; k++) c1[k] ^= a[k] & cm[k]; break;
          case OP_SWAP: for (int k = 0; k < W; k++) { const u64 y = (a[k] ^ c1[k]) & cm[k]; a[k] ^= y; c1[k] ^= y; } break;
          case OP_X: for (int k = 0; k < W; k++) a[k] ^= cm[k]; break;
          case OP_R: for (int k = 0; k < W; k++) a[k] &= ~cm[k]; break;
          case OP_BS0: for (int k = 0; k < W; k++) bb[k] &= ~cm[k]; break;
          case OP_BS1: for (int k = 0; k < W; k++) bb[k] |= cm[k]; break;
          case OP_BINV: for (int k = 0; k < W; k++) bb[k] ^= cm[k]; break;
          case OP_HMR: {
            if (o.bit == nb) memcpy(latch.data(), a, 8 * W);
            const u64 base = mix(0xFEEDULL + pass * 0x2545F4914F6CDD1DULL) + i * 0xD1B54A32D192ED03ULL;
            for (int k = 0; k < W; k++) { const u64 r = mode ? mix(base + (u64)k * 0x9E3779B97F4A7C15ULL) : 0; a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (r & cm[k]); }
          } break;
          default: break;
        }
      }
    }
    for (int w = 0; w < W; w++) {
      u64 dv = o2[0].v[w] ^ o2[1].v[w], dl = 0, wd = 0, rz = 0, rr = 0;
      for (int t = 0; t < 4; t++) { dl |= o2[0].w[t][w] ^ o2[1].w[t][w]; }
      u64 L0 = ~0ULL, L1 = ~0ULL; (void)L0; (void)L1;
      u64 x0 = o2[0].v[w] ^ ~0ULL, x1 = o2[1].v[w] ^ ~0ULL;
      for (int t = 0; t < 4; t++) { x0 ^= o2[0].w[t][w]; x1 ^= o2[1].w[t][w]; }
      rz = x0; rr = x1;
      for (u32 s = 0; s < NQ; s++) wd |= o2[0].all[(size_t)s * W + w] ^ o2[1].all[(size_t)s * W + w];
      vDiff += __builtin_popcountll(dv); lDiff += __builtin_popcountll(dl); rZero += __builtin_popcountll(rz); rRand += __builtin_popcountll(rr); anyWireDiffLanes += __builtin_popcountll(wd);
      for (int b = 0; b < 64; b++) { const int s = w * 64 + b; nByW[wt[s]]++; if ((rr >> b) & 1) rByW[wt[s]]++; }
    }
    for (u32 s = 0; s < NQ; s++) { u64 dd = 0; for (int w = 0; w < W; w++) dd |= o2[0].all[(size_t)s * W + w] ^ o2[1].all[(size_t)s * W + w]; if (dd) wiresChanged[s]++; }
    totalLanes += LANES;
    printf("pass %d (%s weights): lanes %" PRIu64 " | v differs between coin-0 and random runs: %" PRIu64 " | the 4 wires differ: %" PRIu64 " | any of the %u wires differs: %" PRIu64 " | relation broken with coins 0: %" PRIu64 ", random: %" PRIu64 "\n",
           pass, (pass & 1) ? "uniform 18..35" : "official", totalLanes, vDiff, lDiff, NQ, anyWireDiffLanes, rZero, rRand);
    fflush(stdout);
  }
  printf("broken lanes by weight (random outcomes):"); for (int w = 0; w < 36; w++) if (rByW[w]) printf(" w%d:%" PRIu64 "/%" PRIu64, w, rByW[w], nByW[w]); printf("\n");
  int nch = 0; printf("wires whose value at the correction point depends on the outcomes:"); for (u32 s = 0; s < NQ; s++) if (wiresChanged[s]) { nch++; if (nch <= 40) printf(" %u", s); } printf(" (total %d)\n", nch);
  return 0;
}
