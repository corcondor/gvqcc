// pairsim (own tool, w_push34): run parent and child on identical inputs and identical measurement outcomes.
// usage: pairsim parent.kmb child.kmb hmrmap.bin antilog.txt weights.txt seconds nthreads
// Even passes draw error weights from the given distribution, odd passes uniformly from 18..35 (stress).
#include "kmbm.h"
#include <thread>
#include <atomic>
#include <mutex>
#include <chrono>
#include <cinttypes>
#include <cmath>

static const int W = 64, LANES = 64 * W;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };

struct Run { std::vector<u64> q, b, ph; u64 tof = 0; };
static u64 g_forceOp = ~0ULL; static int g_forceCoin = -1;  // optional: force the outcome of one measurement (both circuits)

static void simulate(const Kmb& K, Run& R, u64 seed, u64 pass, const std::vector<u64>* map) {
  std::vector<u64>& q = R.q; std::vector<u64>& bits = R.b; std::vector<u64>& ph = R.ph;
  u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
  std::vector<std::vector<u64>> stk; std::vector<std::vector<u64>> pool;
  KDec d(K); KOp o; size_t hmr = 0; u64 tof = 0;
  auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
  while (d.next(o)) {
    const u64 i = d.i - 1;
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
      case OP_CCX: for (int k = 0; k < W; k++) { c2[k] ^= a[k] & c1[k] & cm[k]; tof += __builtin_popcountll(cm[k]); } break;
      case OP_CCZ: for (int k = 0; k < W; k++) { ph[k] ^= a[k] & c1[k] & c2[k] & cm[k]; tof += __builtin_popcountll(cm[k]); } break;
      case OP_CSWAP: for (int k = 0; k < W; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= y; c2[k] ^= y; tof += __builtin_popcountll(cm[k]); } break;
      case OP_CX: for (int k = 0; k < W; k++) c1[k] ^= a[k] & cm[k]; break;
      case OP_CZ: for (int k = 0; k < W; k++) ph[k] ^= a[k] & c1[k] & cm[k]; break;
      case OP_SWAP: for (int k = 0; k < W; k++) { const u64 y = (a[k] ^ c1[k]) & cm[k]; a[k] ^= y; c1[k] ^= y; } break;
      case OP_Z: for (int k = 0; k < W; k++) ph[k] ^= a[k] & cm[k]; break;
      case OP_X: for (int k = 0; k < W; k++) a[k] ^= cm[k]; break;
      case OP_R: for (int k = 0; k < W; k++) a[k] &= ~cm[k]; break;
      case OP_NEG: for (int k = 0; k < W; k++) ph[k] ^= cm[k]; break;
      case OP_BS0: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] &= ~cm[k]; } break;
      case OP_BS1: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] |= cm[k]; } break;
      case OP_BINV: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] ^= cm[k]; } break;
      case OP_HMR: {
        const u64 key = map ? (*map)[hmr] : i; hmr++;
        const u64 base = mix(seed ^ (pass * 0x2545F4914F6CDD1DULL)) + key * 0xD1B54A32D192ED03ULL;
        u64* b = bp(o.bit);
        for (int k = 0; k < W; k++) { const u64 r = (key == g_forceOp && g_forceCoin >= 0) ? (g_forceCoin ? ~0ULL : 0ULL) : mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); ph[k] ^= a[k] & r & cm[k]; a[k] &= ~cm[k]; b[k] = (b[k] & ~cm[k]) | (r & cm[k]); }
      } break;
      default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
    }
  }
  R.tof = tof;
}

int main(int argc, char** argv) {
  if (argc < 8) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  Kmb P, C; P.load(argv[1]); C.load(argv[2]);
  std::vector<u64> map; { FILE* f = fopen(argv[3], "rb"); u64 v; while (fread(&v, 8, 1, f) == 1) map.push_back(v); fclose(f); }
  std::vector<u32> alog; { FILE* f = fopen(argv[4], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  if (alog.size() != 4095) { fprintf(stderr, "antilog size %zu\n", alog.size()); return 2; }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[5], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  const double budget = atof(argv[6]); const int NT = atoi(argv[7]);
  if (argc >= 10) { g_forceCoin = atoi(argv[8]); g_forceOp = strtoull(argv[9], nullptr, 10); }
  u64 rawPh = 0, rawQ = 0, rawPhOff = 0, nOff = 0, nStrat = 0, rawPhStrat = 0;
  std::vector<u32> sq, eb;
  for (int i = 0; P.regs.count("S" + std::to_string(i)); i++) for (u32 id : P.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; P.regs.count("E" + std::to_string(j)); j++) for (u32 id : P.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  std::vector<u8> isS(P.nq, 0); for (u32 s : sq) isS[s] = 1;
  std::atomic<u64> nextPass{0};
  std::mutex mu;
  u64 lanes = 0, pf = 0, cf = 0, conly = 0, ponly = 0, ptof = 0, ctof = 0; double lastLog = now();
  auto worker = [&]() {
    Run rp, rc;
    std::vector<u64> syn((size_t)sq.size() * W), mk((size_t)eb.size() * W), phx(W);
    for (;;) {
      if (now() - t0 > budget) break;
      const u64 pass = nextPass++;
      Rng g{mix(0x5EED2026ULL + pass * 0x100000001B3ULL)};
      for (auto& v : mk) v = g.next();
      std::fill(syn.begin(), syn.end(), 0); std::fill(phx.begin(), phx.end(), 0);
      std::vector<u32> pos; std::vector<u8> used(4095, 0);
      for (int s = 0; s < LANES; s++) {
        int k;
        if (pass & 1) k = 18 + (int)g.below(18);
        else { const double u = (g.next() >> 11) * (1.0 / 9007199254740992.0); k = 0; while (k + 1 < (int)cdf.size() && u > cdf[k]) k++; }
        const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
        pos.clear();
        while ((int)pos.size() < k) { const u32 p = g.below(4095); if (!used[p]) { used[p] = 1; pos.push_back(p); } }
        u32 S[70] = {0};
        for (u32 p : pos) {
          used[p] = 0;
          const u32 v = 1 + g.below(4095);
          u32 e = (lg[v] + p) % 4095;
          for (int i = 0; i < 70; i++) { S[i] ^= alog[e]; e += p; if (e >= 4095) e -= 4095; }
          u32 par = 0; for (int bb = 0; bb < 12; bb++) if ((v >> bb) & 1) par ^= (mk[(size_t)(p * 12 + bb) * W + w] >> (s & 63)) & 1;
          if (par) phx[w] ^= bit;
        }
        for (int i = 0; i < 70; i++) for (int bb = 0; bb < 12; bb++) if ((S[i] >> bb) & 1) syn[(size_t)(i * 12 + bb) * W + w] |= bit;
      }
      auto run = [&](const Kmb& K, Run& R, const std::vector<u64>* m) {
        R.q.assign((size_t)K.nq * W, 0); R.b.assign((size_t)(K.nb + 16) * W, 0); R.ph.assign(W, 0);
        for (size_t k = 0; k < sq.size(); k++) memcpy(&R.q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
        for (size_t k = 0; k < eb.size(); k++) memcpy(&R.b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
        simulate(K, R, 0xC0FFEE, pass, m);
      };
      run(P, rp, nullptr); run(C, rc, &map);
      auto fails = [&](const Run& R, u64* f) {
        for (int w = 0; w < W; w++) f[w] = R.ph[w] ^ phx[w];
        for (size_t k = 0; k < sq.size(); k++) for (int w = 0; w < W; w++) f[w] |= R.q[(size_t)sq[k] * W + w] ^ syn[k * W + w];
        for (u32 s = 0; s < P.nq; s++) if (!isS[s]) for (int w = 0; w < W; w++) f[w] |= R.q[(size_t)s * W + w];
      };
      u64 fp[W], fc[W]; fails(rp, fp); fails(rc, fc);
      u64 dph[W], dq[W]; for (int w = 0; w < W; w++) { dph[w] = rp.ph[w] ^ rc.ph[w]; dq[w] = 0; }
      for (u32 s = 0; s < P.nq; s++) for (int w = 0; w < W; w++) dq[w] |= rp.q[(size_t)s * W + w] ^ rc.q[(size_t)s * W + w];
      std::lock_guard<std::mutex> lk(mu);
      { u64 a = 0, b = 0; for (int w = 0; w < W; w++) { a += __builtin_popcountll(dph[w]); b += __builtin_popcountll(dq[w]); } rawPh += a; rawQ += b; if (pass & 1) { rawPhStrat += a; nStrat += LANES; } else { rawPhOff += a; nOff += LANES; } }
      lanes += LANES; ptof += rp.tof; ctof += rc.tof;
      for (int w = 0; w < W; w++) { pf += __builtin_popcountll(fp[w]); cf += __builtin_popcountll(fc[w]); conly += __builtin_popcountll(fc[w] & ~fp[w]); ponly += __builtin_popcountll(fp[w] & ~fc[w]); }
      static bool told = false;
      if (conly && !told) { told = true; printf("CHILD-ONLY failure first seen at pass %" PRIu64 "\n", pass); fflush(stdout); }
      if (now() - lastLog > 300) {
        lastLog = now();
        printf("[%.0fs] shots %" PRIu64 " parent fail %" PRIu64 " child fail %" PRIu64 " child-only %" PRIu64 " parent-only %" PRIu64 " mean paid parent %.2f child %.2f\n",
               now() - t0, lanes, pf, cf, conly, ponly, (double)ptof / lanes, (double)ctof / lanes);
        fflush(stdout);
      }
    }
  };
  std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(worker);
  for (auto& t : th) t.join();
  printf("FINAL shots %" PRIu64 " parent fail %" PRIu64 " child fail %" PRIu64 " child-only %" PRIu64 " parent-only %" PRIu64 " mean paid parent %.3f child %.3f saving %.3f\n",
         lanes, pf, cf, conly, ponly, (double)ptof / lanes, (double)ctof / lanes, (double)(ptof - ctof) / lanes);
  printf("RAW parent-vs-child: phase differs on %" PRIu64 " lanes (official-weights lanes %" PRIu64 "/%" PRIu64 ", uniform 18..35 lanes %" PRIu64 "/%" PRIu64 "), wire values differ on %" PRIu64 " lanes\n",
         rawPh, rawPhOff, nOff, rawPhStrat, nStrat, rawQ);
  return 0;
}
