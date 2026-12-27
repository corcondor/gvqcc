// dupvals (own tool, w_push34): value-level census of repeated products over the whole circuit (valid benchmark inputs).
// Every CCX is simulated exactly (all classical conditions); its product a&b over 4096 lanes is hashed.
// Reports how much of the executed paid recomputes a product function already computed earlier, by op distance.
// usage: dupvals circuit.kmb antilog.txt weights.txt out.tsv
#include "kmbm.h"
#include <algorithm>
#include <chrono>
#include <cinttypes>
#include <unordered_map>

static const int W = 64, LANES = 64 * W;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };

struct G { u64 op; u64 h; u32 q[3]; float ex; u8 kind; u8 zero; };

int main(int argc, char** argv) {
  if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  Kmb K; K.load(argv[1]);
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[3], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  std::vector<u8> isS(K.nq, 0); for (u32 s : sq) isS[s] = 1;
  std::vector<u64> q((size_t)K.nq * W, 0), b((size_t)(K.nb + 16) * W, 0), ph(W, 0), syn(sq.size() * (size_t)W), mk(eb.size() * (size_t)W), phx(W);
  Rng g{mix(0x5EED2027ULL)};
  for (auto& v : mk) v = g.next();
  std::vector<u32> pos; std::vector<u8> used(4095, 0);
  for (int s = 0; s < LANES; s++) {
    int k; { const double u = (g.next() >> 11) * (1.0 / 9007199254740992.0); k = 0; while (k + 1 < (int)cdf.size() && u > cdf[k]) k++; }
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
  for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
  for (size_t k = 0; k < eb.size(); k++) memcpy(&b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
  std::vector<G> gates;
  u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
  std::vector<std::vector<u64>> stk;
  KDec d(K); KOp o;
  auto bp = [&](u32 bb) { return &b[(size_t)bb * W]; };
  const u64 seed = 0xC0FFEE, pass = 0;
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
    if (o.base == OP_CCX || o.base == OP_CCZ || o.base == OP_CSWAP) {
      G x{}; x.op = i; x.q[0] = o.q[0]; x.q[1] = o.q[1]; x.q[2] = o.q[2]; x.kind = o.base;
      int ex = 0; for (int k = 0; k < W; k++) ex += __builtin_popcountll(cm[k]);
      x.ex = (float)ex / LANES;
      // plane key: {a, b, a^b} each complemented so that lane 0 is 0, order ignored (products equal up to affine terms)
      u64 h = mix(i * 2654435761ULL + 17), any = 0;
      if (o.base == OP_CCX) {
        const u64 fa = (a[0] & 1) ? ~0ULL : 0, fb = (c1[0] & 1) ? ~0ULL : 0, fc = ((a[0] ^ c1[0]) & 1) ? ~0ULL : 0;
        u64 ha = 7, hb = 7, hc = 7;
        for (int k = 0; k < W; k++) {
          any |= a[k] & c1[k];
          ha = mix((ha + 0x9E3779B97F4A7C15ULL) ^ a[k] ^ fa); hb = mix((hb + 0x9E3779B97F4A7C15ULL) ^ c1[k] ^ fb);
          hc = mix((hc + 0x9E3779B97F4A7C15ULL) ^ a[k] ^ c1[k] ^ fc);
        }
        u64 s3[3] = {ha, hb, hc}; std::sort(s3, s3 + 3);
        h = mix(mix(s3[0]) ^ s3[1]) ^ mix(s3[2] + 0x632BE59BD9B4E019ULL);
      }
      x.h = h; x.zero = (o.base == OP_CCX && !any);
      gates.push_back(x);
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
  u64 nf = 0; for (int w = 0; w < W; w++) nf += __builtin_popcountll(f[w]);
  double total = 0; for (auto& x : gates) total += x.ex;
  printf("simulated %d lanes, failing %" PRIu64 ", static paid %zu, mean executed paid %.1f (%.0f s)\n", LANES, nf, gates.size(), total, now() - t0);
  // repeated products: for each CCX, distance to the previous CCX computing the same product function
  std::unordered_map<u64, size_t> last;
  const u64 B[] = {100, 1000, 10000, 100000, 1000000, ~0ULL};
  double sum[6] = {0}; u64 cnt[6] = {0};
  double zeroEx = 0; u64 zeroN = 0;
  std::unordered_map<u64, std::pair<double, u64>> group;   // hash -> (sum exec, count)
  std::unordered_map<u64, size_t> first;
  for (size_t i = 0; i < gates.size(); i++) {
    const G& x = gates[i];
    if (x.kind != OP_CCX) continue;
    if (x.zero) { zeroEx += x.ex; zeroN++; continue; }
    auto& gr = group[x.h]; gr.first += x.ex; gr.second++;
    if (!first.count(x.h)) first[x.h] = i;
    auto it = last.find(x.h);
    if (it != last.end()) {
      const u64 dist = x.op - gates[it->second].op;
      for (int t = 0; t < 6; t++) if (dist <= B[t]) { sum[t] += x.ex; cnt[t]++; }
    }
    last[x.h] = i;
  }
  printf("CCX with product identically zero on all lanes: %" PRIu64 " (executed %.1f)\n", zeroN, zeroEx);
  printf("distinct product functions %zu\n", group.size());
  for (int t = 0; t < 6; t++) printf("repeat of a product within %-8s ops: gates %" PRIu64 " executed paid %.1f\n",
                                     B[t] == ~0ULL ? "any" : std::to_string(B[t]).c_str(), cnt[t], sum[t]);
  // largest groups
  std::vector<std::pair<double, u64>> big;
  for (auto& kv : group) if (kv.second.second > 1) big.push_back({kv.second.first, kv.first});
  std::sort(big.rbegin(), big.rend());
  FILE* out = fopen(argv[4], "w");
  std::unordered_map<u64, std::vector<size_t>> members;
  for (size_t t = 0; t < big.size() && t < 3000; t++) members[big[t].second];
  for (size_t i = 0; i < gates.size(); i++) { auto it = members.find(gates[i].h); if (gates[i].kind == OP_CCX && it != members.end()) it->second.push_back(i); }
  for (size_t t = 0; t < big.size() && t < 3000; t++) {
    auto& m = members[big[t].second];
    fprintf(out, "group exec %.2f count %zu first_op %" PRIu64 " last_op %" PRIu64 " :", big[t].first, m.size(), gates[m.front()].op, gates[m.back()].op);
    for (size_t j = 0; j < m.size() && j < 12; j++) fprintf(out, " %" PRIu64 "(q%u,q%u>q%u %.2f)", gates[m[j]].op, gates[m[j]].q[0], gates[m[j]].q[1], gates[m[j]].q[2], gates[m[j]].ex);
    fprintf(out, "\n");
  }
  fclose(out);
  double bigEx = 0; for (size_t t = 0; t < big.size() && t < 20; t++) bigEx += big[t].first;
  printf("groups with repeats %zu; top-20 groups hold %.1f executed paid\n", big.size(), bigEx);
  return 0;
}
