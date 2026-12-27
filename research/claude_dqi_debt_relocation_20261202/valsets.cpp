// valsets (own tool, w_push34): value-level structure of the paid gates on valid benchmark inputs (input model of pairsim2).
// (1) gates whose product is always 0, or always equals one control (the CCX would be a CNOT), CSWAPs that never act;
// (2) multiplication layers whose operand takes unusually few values (fixed norm / subfield / mostly zero), from pass 0.
// usage: valsets circuit.kmb antilog.txt weights.txt seconds nthreads out.tsv
#include "kmbm.h"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <mutex>
#include <thread>
#include <unordered_map>

static const int W = 64, LANES = 64 * W;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };

int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  Kmb K; K.load(argv[1]);
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  if (alog.size() != 4095) { fprintf(stderr, "antilog size %zu\n", alog.size()); return 2; }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[3], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  const double budget = atof(argv[4]); const int NT = atoi(argv[5]);
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  std::vector<u8> isS(K.nq, 0); for (u32 s : sq) isS[s] = 1;
  size_t npaid = 0;
  { KDec d(K); KOp o; while (d.next(o)) if (o.base == OP_CCX || o.base == OP_CCZ || o.base == OP_CSWAP) npaid++; }
  printf("ops %" PRIu64 " qubits %u static paid gates %zu, syndrome bits %zu, mask bits %zu\n", K.nops, K.nq, npaid, sq.size(), eb.size()); fflush(stdout);
  std::vector<u8> flags(npaid, 0);
  std::vector<u64> rop(npaid), rva(npaid * (size_t)W), rvb(npaid * (size_t)W), rcm(npaid * (size_t)W);
  std::vector<u8> rkind(npaid); std::vector<u32> rsig(npaid);
  std::atomic<u64> nextPass{0};
  std::mutex mu;
  u64 lanes[2] = {0, 0}, fails[2] = {0, 0};
  auto worker = [&]() {
    std::vector<u64> q, b, ph;
    std::vector<u64> syn(sq.size() * (size_t)W), mk(eb.size() * (size_t)W), phx(W);
    std::vector<u8> fl(npaid, 0);
    for (;;) {
      const u64 pass = nextPass++;
      if (pass > 0 && now() - t0 > budget) break;
      Rng g{mix(0x5EED2027ULL + pass * 0x100000001B3ULL)};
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
      q.assign((size_t)K.nq * W, 0); b.assign((size_t)(K.nb + 16) * W, 0); ph.assign(W, 0);
      for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
      for (size_t k = 0; k < eb.size(); k++) memcpy(&b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
      u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
      std::vector<std::vector<u64>> stk; std::vector<u32> sigstk(1, 0);
      KDec d(K); KOp o; size_t gi = 0;
      auto bp = [&](u32 bb) { return &b[(size_t)bb * W]; };
      const u64 seed = 0xC0FFEE;
      while (d.next(o)) {
        const u64 i = d.i - 1;
        if (o.base == OP_POP) {
          if (o.op & 128) {
            stk.emplace_back(top, top + W); sigstk.push_back(sigstk.back() * 1000003u + o.cond + 0x9E37u);
            const u64* bb = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= bb[k] ^ inv;
          } else if (!stk.empty()) { memcpy(top, stk.back().data(), 8 * W); stk.pop_back(); sigstk.pop_back(); }
          continue;
        }
        if (o.hascond) { const u64* bb = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (bb[k] ^ inv); }
        else memcpy(cm, top, 8 * W);
        u64* a = o.nq >= 1 ? &q[(size_t)o.q[0] * W] : nullptr;
        u64* c1 = o.nq >= 2 ? &q[(size_t)o.q[1] * W] : nullptr;
        u64* c2 = o.nq >= 3 ? &q[(size_t)o.q[2] * W] : nullptr;
        if (o.base == OP_CCX || o.base == OP_CCZ || o.base == OP_CSWAP) {
          u64 ex = 0, pr = 0, anb = 0, bna = 0, sw = 0;
          for (int k = 0; k < W; k++) {
            const u64 x = a[k], y = c1[k];
            ex |= cm[k];
            if (o.base == OP_CSWAP) sw |= (c1[k] ^ c2[k]) & x & cm[k];
            else if (o.base == OP_CCX) { pr |= x & y & cm[k]; anb |= x & ~y & cm[k]; bna |= y & ~x & cm[k]; }
            else { pr |= x & y & c2[k] & cm[k]; anb = 1; bna = 1; }
          }
          fl[gi] |= (ex ? 1 : 0) | (pr ? 2 : 0) | (anb ? 4 : 0) | (bna ? 8 : 0) | (sw ? 16 : 0);
          if (pass == 0) {
            rop[gi] = i; rkind[gi] = o.base; rsig[gi] = sigstk.back() * 31u + (o.hascond ? o.cond + 1u : 0u);
            memcpy(&rva[gi * W], a, 8 * W); memcpy(&rvb[gi * W], c1, 8 * W); memcpy(&rcm[gi * W], cm, 8 * W);
          }
          gi++;
        }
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
          case OP_BS0: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] &= ~cm[k]; } break;
          case OP_BS1: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] |= cm[k]; } break;
          case OP_BINV: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] ^= cm[k]; } break;
          case OP_HMR: {
            const u64 base = mix(seed ^ (pass * 0x2545F4914F6CDD1DULL)) + i * 0xD1B54A32D192ED03ULL;
            u64* bb = bp(o.bit);
            for (int k = 0; k < W; k++) { const u64 r = mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); ph[k] ^= a[k] & r & cm[k]; a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (r & cm[k]); }
          } break;
          default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
        }
      }
      u64 f[W]; for (int k = 0; k < W; k++) f[k] = ph[k] ^ phx[k];
      for (size_t k = 0; k < sq.size(); k++) for (int w = 0; w < W; w++) f[w] |= q[(size_t)sq[k] * W + w] ^ syn[k * W + w];
      for (u32 s = 0; s < K.nq; s++) if (!isS[s]) for (int w = 0; w < W; w++) f[w] |= q[(size_t)s * W + w];
      std::lock_guard<std::mutex> lk(mu);
      lanes[pass & 1] += LANES; for (int k = 0; k < W; k++) fails[pass & 1] += __builtin_popcountll(f[k]);
      if (pass == 0) { printf("pass 0 done after %.0f s\n", now() - t0); fflush(stdout); }
    }
    std::lock_guard<std::mutex> lk(mu);
    for (size_t k = 0; k < npaid; k++) flags[k] |= fl[k];
  };
  std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(worker);
  for (auto& t : th) t.join();
  printf("sanity: official-weight lanes %" PRIu64 " failing %" PRIu64 " | uniform 18..35 lanes %" PRIu64 " failing %" PRIu64 "  (%.0f s)\n",
         lanes[0], fails[0], lanes[1], fails[1], now() - t0);
  auto frac = [&](size_t g) { int c = 0; for (int w = 0; w < W; w++) c += __builtin_popcountll(rcm[g * W + w]); return (double)c / LANES; };
  double meanPaid = 0; for (size_t g = 0; g < npaid; g++) meanPaid += frac(g);
  printf("mean executed paid (pass 0) %.1f\n", meanPaid);
  // (1) candidate reducible gates
  FILE* out = fopen(argv[6], "w");
  u64 nNever = 0, n[4] = {0}; double s[4] = {0};
  const char* why4[4] = {"cswap_never_acts", "product_always_zero", "a_implies_b", "b_implies_a"};
  for (size_t g = 0; g < npaid; g++) {
    const u8 x = flags[g]; const u8 kd = rkind[g];
    if (!(x & 1)) { nNever++; continue; }
    int why = -1;
    if (kd == OP_CSWAP) { if (!(x & 16)) why = 0; }
    else if (!(x & 2)) why = 1;
    else if (kd == OP_CCX && !(x & 4)) why = 2;
    else if (kd == OP_CCX && !(x & 8)) why = 3;
    if (why >= 0) { n[why]++; s[why] += frac(g); fprintf(out, "G %zu %" PRIu64 " %s exec %.4f\n", g, rop[g], why4[why], frac(g)); }
  }
  printf("never executed in any lane %" PRIu64 "\n", nNever);
  for (int t = 0; t < 4; t++) printf("candidate %-20s gates %" PRIu64 " expected paid %.2f\n", why4[t], n[t], s[t]);
  // (2) operand value sets per layer, executed lanes of pass 0 only
  size_t start = 0; u64 nlayers = 0, nsmall = 0; double paidSmall = 0, paidChecked = 0;
  for (size_t k = 1; k <= npaid; k++) {
    if (k < npaid && rop[k] - rop[k - 1] <= 400 && rsig[k] == rsig[k - 1]) continue;
    const size_t len = k - start;
    const u64* m = &rcm[start * W];
    int ne = 0; for (int w = 0; w < W; w++) ne += __builtin_popcountll(m[w]);
    if (len >= 12 && ne >= 64) {
      nlayers++;
      bool counted = false, flagged = false;
      for (int side = 0; side < 2; side++) {
        std::vector<std::vector<u64>> piv, basis; std::vector<int> pbit;
        for (size_t g = start; g < k && basis.size() <= 24; g++) {
          const u64* src = side ? &rvb[g * W] : &rva[g * W];
          std::vector<u64> v(W), v0(W);
          for (int w = 0; w < W; w++) v[w] = v0[w] = src[w] & m[w];
          for (size_t j = 0; j < piv.size(); j++) if ((v[pbit[j] >> 6] >> (pbit[j] & 63)) & 1) for (int w = 0; w < W; w++) v[w] ^= piv[j][w];
          int hb = -1; for (int w = 0; w < W; w++) if (v[w]) { hb = w * 64 + __builtin_ctzll(v[w]); break; }
          if (hb >= 0) { piv.push_back(v); pbit.push_back(hb); basis.push_back(v0); }
        }
        const int dim = (int)basis.size();
        if (dim < 4 || dim > 24) continue;
        std::unordered_map<u64, int> cnt;
        for (int L = 0; L < LANES; L++) {
          if (!((m[L >> 6] >> (L & 63)) & 1)) continue;
          u64 key = 0; for (int j = 0; j < dim; j++) key |= ((basis[j][L >> 6] >> (L & 63)) & 1ULL) << j;
          cnt[key]++;
        }
        int mode = 0; for (auto& kv : cnt) mode = std::max(mode, kv.second);
        const double full = std::pow(2.0, dim); const double expect = full * (1.0 - std::exp(-(double)ne / full));
        if (!counted) { paidChecked += len * ((double)ne / LANES); counted = true; }
        if ((double)cnt.size() < 0.7 * expect) {
          fprintf(out, "L op %" PRIu64 " gate %zu size %zu side %d dim %d lanes %d distinct %zu expected %.0f mode %d\n",
                  rop[start], start, len, side, dim, ne, cnt.size(), expect, mode);
          nsmall++; flagged = true;
        }
      }
      if (flagged) paidSmall += len * ((double)ne / LANES);
    }
    start = k;
  }
  fclose(out);
  printf("layers checked %" PRIu64 " (expected paid with a 4..24-dim operand %.0f), operand sides with unusually few values %" PRIu64 " (paid in those layers %.0f)\n",
         nlayers, paidChecked, nsmall, paidSmall);
  return 0;
}
