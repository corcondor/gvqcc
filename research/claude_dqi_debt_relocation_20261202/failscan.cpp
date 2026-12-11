// failscan (own tool, w_push34): bit-parallel simulation of the DQI circuit on inputs from several FAMILIES (official sampler
// and structured samplers that raise the chance of algebraic degeneracies), reporting the failing lanes together with their
// inputs (error positions and values), and a snapshot of chosen wires at a chosen op (entropy of "parked" wires).
// usage: failscan in.kmb antilog.txt weights.txt families(comma list) seconds_per_family nthreads outdir seed [snapOp snapwires.txt]
#include "kmbm.h"
#include <thread>
#include <atomic>
#include <mutex>
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <algorithm>
#include <string>
#include <sstream>

static const int W = 64, LANES = 64 * W;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };

static void simulate(const Kmb& K, std::vector<u64>& q, std::vector<u64>& bits, std::vector<u64>& ph, u64 seed, u64 pass,
                     u64 snapOp, const std::vector<u32>& snapW, std::vector<u64>* snapOut) {
  u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
  std::vector<std::vector<u64>> stk;
  KDec d(K); KOp o;
  auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
  while (d.next(o)) {
    const u64 i = d.i - 1;
    if (snapOut && i == snapOp) { for (size_t s = 0; s < snapW.size(); s++) memcpy(&(*snapOut)[s * W], &q[(size_t)snapW[s] * W], 8 * W); }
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
      case OP_CCZ: for (int k = 0; k < W; k++) ph[k] ^= a[k] & c1[k] & c2[k] & cm[k]; break;
      case OP_CSWAP: for (int k = 0; k < W; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= y; c2[k] ^= y; } break;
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
        const u64 base = mix(seed ^ (pass * 0x2545F4914F6CDD1DULL)) + i * 0xD1B54A32D192ED03ULL;
        u64* b = bp(o.bit);
        for (int k = 0; k < W; k++) { const u64 r = mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); ph[k] ^= a[k] & r & cm[k]; a[k] &= ~cm[k]; b[k] = (b[k] & ~cm[k]) | (r & cm[k]); }
      } break;
      default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
    }
  }
}

struct Fam { int step, size; int val; bool consec; bool official; };
// val: 0 uniform nonzero, 1 in GF(64)*, 2 one common value, 3 power law v = alpha^(c*p+d)
static Fam famOf(int f) {
  switch (f) {
    case 0: return {1, 4095, 0, false, true};
    case 1: return {65, 63, 0, false, false};
    case 2: return {39, 105, 0, false, false};
    case 3: return {1, 4095, 1, false, false};
    case 4: return {1, 4095, 2, false, false};
    case 5: return {1, 4095, 0, true, false};
    case 6: return {65, 63, 1, false, false};
    case 7: return {1, 4095, 3, false, false};
    case 8: return {45, 91, 0, false, false};
    case 9: return {1, 4095, 0, false, false};   // uniform weights 18..35, otherwise official-like
    case 10: return {13, 315, 0, false, false};
    case 11: return {5, 819, 0, false, false};
    case 12: return {9, 455, 0, false, false};
    default: fprintf(stderr, "bad family %d\n", f); exit(2);
  }
}

int main(int argc, char** argv) {
  if (argc < 9) { fprintf(stderr, "usage: failscan in.kmb antilog weights families secs nthreads outdir seed [snapOp snapwires]\n"); return 1; }
  const double t0 = now();
  Kmb P; P.load(argv[1]);
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  if (alog.size() != 4095) { fprintf(stderr, "antilog size %zu\n", alog.size()); return 2; }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[3], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  std::vector<int> fams; { std::stringstream ss(argv[4]); std::string tok; while (std::getline(ss, tok, ',')) fams.push_back(atoi(tok.c_str())); }
  const double secs = atof(argv[5]); const int NT = atoi(argv[6]); const std::string outdir = argv[7]; const u64 seed0 = strtoull(argv[8], 0, 10);
  u64 snapOp = ~0ULL; std::vector<u32> snapW;
  if (argc >= 11) { snapOp = strtoull(argv[9], 0, 10); FILE* f = fopen(argv[10], "r"); u32 w; while (fscanf(f, "%u", &w) == 1) snapW.push_back(w); fclose(f); }
  std::vector<u32> sq, eb;
  for (int i = 0; P.regs.count("S" + std::to_string(i)); i++) for (u32 id : P.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; P.regs.count("E" + std::to_string(j)); j++) for (u32 id : P.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  std::vector<u8> isS(P.nq, 0); for (u32 s : sq) isS[s] = 1;
  printf("[%.0fs] failscan: %zu families, %.0f s each, %d threads, snapshot wires %zu\n", now() - t0, fams.size(), secs, NT, snapW.size()); fflush(stdout);

  for (int fam : fams) {
    const Fam F = famOf(fam);
    const double tf = now();
    std::atomic<u64> nextPass{0}; std::mutex mu;
    u64 lanes = 0, nfailV = 0, nfailP = 0, nfailAny = 0; u64 snapLanes = 0;
    FILE* ff = fopen((outdir + "/fail_fam" + std::to_string(fam) + ".tsv").c_str(), "w");
    FILE* fs = snapW.empty() ? nullptr : fopen((outdir + "/snap_fam" + std::to_string(fam) + ".tsv").c_str(), "w");
    fprintf(ff, "# pass lane weight type(V=value,P=phase,B=both) pos:val ...\n");
    auto worker = [&]() {
      std::vector<u64> q, b, ph(W), syn((size_t)sq.size() * W), mk((size_t)eb.size() * W), phx(W), snapBuf(snapW.size() * (size_t)W);
      std::vector<std::vector<std::pair<u16, u16>>> info(LANES);
      for (;;) {
        if (now() - tf > secs) break;
        const u64 pass = nextPass++;
        Rng g{mix(seed0 * 0x9E3779B97F4A7C15ULL + (u64)fam * 0x1000193ULL + pass * 0x100000001B3ULL + 12345)};
        for (auto& v : mk) v = g.next();
        std::fill(syn.begin(), syn.end(), 0); std::fill(phx.begin(), phx.end(), 0);
        std::vector<int> lk(LANES);
        std::vector<u32> pool; std::vector<u8> used(4095, 0);
        for (int s = 0; s < LANES; s++) {
          int k;
          if (F.official) { const double u = (g.next() >> 11) * (1.0 / 9007199254740992.0); k = 0; while (k + 1 < (int)cdf.size() && u > cdf[k]) k++; }
          else k = 18 + (int)g.below(18);
          if (k > F.size) k = F.size;
          lk[s] = k;
          std::vector<u32> pos; pos.clear();
          if (F.consec) {
            u32 dlt; do { dlt = 1 + g.below(4094); } while (std::__gcd(dlt, 4095u) != 1);
            const u32 a = g.below(4095); for (int t = 0; t < k; t++) pos.push_back((a + (u64)dlt * t) % 4095);
          } else {
            const u32 st = g.below(4095);
            pool.clear(); for (int t = 0; t < F.size; t++) pool.push_back((st + (u64)F.step * t) % 4095);
            while ((int)pos.size() < k) { const u32 p = pool[g.below((u32)pool.size())]; if (!used[p]) { used[p] = 1; pos.push_back(p); } }
            for (u32 p : pos) used[p] = 0;
          }
          const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
          u32 S[70] = {0}; info[s].clear();
          u32 cval = 1 + g.below(4095); const u32 cc = g.below(4095), dd = g.below(4095);
          for (u32 p : pos) {
            u32 v;
            switch (F.val) {
              case 1: v = alog[(65 * g.below(63)) % 4095]; break;
              case 2: v = cval; break;
              case 3: v = alog[(((u64)cc * p) + dd) % 4095]; break;
              default: v = 1 + g.below(4095);
            }
            info[s].push_back({(u16)p, (u16)v});
            u32 e = (lg[v] + p) % 4095;
            for (int i = 0; i < 70; i++) { S[i] ^= alog[e]; e += p; if (e >= 4095) e -= 4095; }
            u32 par = 0; for (int bb = 0; bb < 12; bb++) if ((v >> bb) & 1) par ^= (mk[(size_t)(p * 12 + bb) * W + w] >> (s & 63)) & 1;
            if (par) phx[w] ^= bit;
          }
          for (int i = 0; i < 70; i++) for (int bb = 0; bb < 12; bb++) if ((S[i] >> bb) & 1) syn[(size_t)(i * 12 + bb) * W + w] |= bit;
        }
        q.assign((size_t)P.nq * W, 0); b.assign((size_t)(P.nb + 16) * W, 0); std::fill(ph.begin(), ph.end(), 0);
        for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
        for (size_t k = 0; k < eb.size(); k++) memcpy(&b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
        simulate(P, q, b, ph, 0xC0FFEE, pass, snapOp, snapW, snapW.empty() ? nullptr : &snapBuf);
        u64 fv[W], fp[W];
        for (int w = 0; w < W; w++) { fp[w] = ph[w] ^ phx[w]; fv[w] = 0; }
        for (size_t k = 0; k < sq.size(); k++) for (int w = 0; w < W; w++) fv[w] |= q[(size_t)sq[k] * W + w] ^ syn[k * W + w];
        for (u32 s = 0; s < P.nq; s++) if (!isS[s]) for (int w = 0; w < W; w++) fv[w] |= q[(size_t)s * W + w];
        std::lock_guard<std::mutex> lk2(mu);
        lanes += LANES;
        for (int s = 0; s < LANES; s++) {
          const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
          const bool v = fv[w] & bit, p = fp[w] & bit;
          if (v) nfailV++; if (p) nfailP++;
          if (v || p) {
            nfailAny++;
            fprintf(ff, "%" PRIu64 " %d %d %c", pass, s, lk[s], v && p ? 'B' : (v ? 'V' : 'P'));
            for (auto& pv : info[s]) fprintf(ff, " %u:%u", pv.first, pv.second);
            fprintf(ff, "\n");
          }
        }
        fflush(ff);
        if (fs && snapLanes < 16384) {
          for (int s = 0; s < LANES; s++) {
            const int w = s >> 6; const u64 bit = 1ULL << (s & 63); u64 pat = 0;
            for (size_t k = 0; k < snapW.size() && k < 64; k++) if (snapBuf[k * W + w] & bit) pat |= 1ULL << k;
            fprintf(fs, "%d %016" PRIx64 "\n", lk[s], pat);
          }
          snapLanes += LANES; fflush(fs);
        }
      }
    };
    std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(worker);
    for (auto& t : th) t.join();
    fclose(ff); if (fs) fclose(fs);
    printf("[%.0fs] FAMILY %d (step %d size %d val %d consec %d official %d): lanes %" PRIu64 ", failing lanes %" PRIu64 " (value %" PRIu64 ", phase %" PRIu64 "), rate %.3e\n",
           now() - t0, fam, F.step, F.size, F.val, (int)F.consec, (int)F.official, lanes, nfailAny, nfailV, nfailP, lanes ? (double)nfailAny / lanes : 0.0);
    fflush(stdout);
  }
  return 0;
}
