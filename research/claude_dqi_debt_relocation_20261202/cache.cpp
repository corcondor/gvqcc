// cache (own tool, w_push34): how much recomputation could be served from free (zero) qubits?
// pass 0 (4096 valid lanes, exact classical conditions).  For each CCX: plane key of its product, execution fraction.
// Capacity over time = number of zero qubits (statically: after unconditional HMR/R or never written; or by value over all lanes).
// Greedy interval selection: keep a product bit on a free qubit from an earlier unconditional computation until the later gate.
// This is only an upper-level census (equality by values, qubit moves by SWAP assumed free); nothing is rewritten.
// usage: cache circuit.kmb antilog.txt weights.txt out.tsv
#include "kmbm.h"
#include <algorithm>
#include <chrono>
#include <cinttypes>
#include <unordered_map>

static const int W = 64, LANES = 64 * W, BIN = 256;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };
struct G { u64 op, h; float ex; u8 uncond, zero; u32 q0, q1, q2; };

struct SegTree {
  int n; std::vector<int> mn, lz;
  void build(const std::vector<int>& v) { n = (int)v.size(); mn.assign(4 * n, 0); lz.assign(4 * n, 0); build(1, 0, n - 1, v); }
  void build(int x, int l, int r, const std::vector<int>& v) { if (l == r) { mn[x] = v[l]; return; } int m = (l + r) / 2; build(2 * x, l, m, v); build(2 * x + 1, m + 1, r, v); mn[x] = std::min(mn[2 * x], mn[2 * x + 1]); }
  void push(int x) { if (lz[x]) { for (int c = 2 * x; c <= 2 * x + 1; c++) { mn[c] += lz[x]; lz[c] += lz[x]; } lz[x] = 0; } }
  int query(int x, int l, int r, int a, int b) { if (b < l || r < a) return 1 << 30; if (a <= l && r <= b) return mn[x]; push(x); int m = (l + r) / 2; return std::min(query(2 * x, l, m, a, b), query(2 * x + 1, m + 1, r, a, b)); }
  void add(int x, int l, int r, int a, int b, int v) { if (b < l || r < a) return; if (a <= l && r <= b) { mn[x] += v; lz[x] += v; return; } push(x); int m = (l + r) / 2; add(2 * x, l, m, a, b, v); add(2 * x + 1, m + 1, r, a, b, v); mn[x] = std::min(mn[2 * x], mn[2 * x + 1]); }
};

int main(int argc, char** argv) {
  if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq;
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[3], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  std::vector<u64> q((size_t)NQ * W, 0), b((size_t)(K.nb + 16) * W, 0), syn(sq.size() * (size_t)W), mk(eb.size() * (size_t)W);
  Rng g{mix(0x5EED2027ULL)};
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
  }
  for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
  for (size_t k = 0; k < eb.size(); k++) memcpy(&b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
  std::vector<u8> szero(NQ, 1), vzero(NQ, 1);
  for (u32 s : sq) szero[s] = 0;
  auto isz = [&](u32 w) { const u64* p = &q[(size_t)w * W]; u64 o = 0; for (int k = 0; k < W; k++) o |= p[k]; return o == 0; };
  int ns = 0, nv = 0; for (u32 w = 0; w < NQ; w++) { vzero[w] = isz(w); ns += szero[w]; nv += vzero[w]; }
  const size_t nbin = (size_t)(K.nops / BIN) + 1;
  std::vector<int> capS(nbin, 1 << 20), capV(nbin, 1 << 20);
  std::vector<G> gates;
  u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
  std::vector<std::vector<u64>> stk; int depth = 0;
  KDec d(K); KOp o;
  auto bp = [&](u32 bb) { return &b[(size_t)bb * W]; };
  auto setS = [&](u32 w, u8 z) { if (szero[w] != z) { ns += z ? 1 : -1; szero[w] = z; } };
  auto upV = [&](u32 w) { const u8 z = isz(w); if (vzero[w] != z) { nv += z ? 1 : -1; vzero[w] = z; } };
  while (d.next(o)) {
    const u64 i = d.i - 1;
    const size_t bin = (size_t)(i / BIN);
    if (ns < capS[bin]) capS[bin] = ns;
    if (nv < capV[bin]) capV[bin] = nv;
    if (o.base == OP_POP) {
      if (o.op & 128) { depth++; stk.emplace_back(top, top + W); const u64* bb = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= bb[k] ^ inv; }
      else if (!stk.empty()) { depth--; memcpy(top, stk.back().data(), 8 * W); stk.pop_back(); }
      continue;
    }
    if (o.hascond) { const u64* bb = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (bb[k] ^ inv); }
    else memcpy(cm, top, 8 * W);
    u64* a = o.nq >= 1 ? &q[(size_t)o.q[0] * W] : nullptr;
    u64* c1 = o.nq >= 2 ? &q[(size_t)o.q[1] * W] : nullptr;
    u64* c2 = o.nq >= 3 ? &q[(size_t)o.q[2] * W] : nullptr;
    if (o.base == OP_CCX) {
      int ex = 0; for (int k = 0; k < W; k++) ex += __builtin_popcountll(cm[k]);
      G x{}; x.op = i; x.ex = (float)ex / LANES; x.uncond = !o.hascond && depth == 0; x.q0 = o.q[0]; x.q1 = o.q[1]; x.q2 = o.q[2];
      const u64 fa = (a[0] & 1) ? ~0ULL : 0, fb = (c1[0] & 1) ? ~0ULL : 0, fc = ((a[0] ^ c1[0]) & 1) ? ~0ULL : 0;
      u64 ha = 7, hb = 7, hc = 7, any = 0;
      for (int k = 0; k < W; k++) {
        any |= a[k] & c1[k];
        ha = mix((ha + 0x9E3779B97F4A7C15ULL) ^ a[k] ^ fa); hb = mix((hb + 0x9E3779B97F4A7C15ULL) ^ c1[k] ^ fb);
        hc = mix((hc + 0x9E3779B97F4A7C15ULL) ^ a[k] ^ c1[k] ^ fc);
      }
      u64 s3[3] = {ha, hb, hc}; std::sort(s3, s3 + 3);
      x.h = mix(mix(s3[0]) ^ s3[1]) ^ mix(s3[2] + 0x632BE59BD9B4E019ULL);
      x.zero = !any;
      gates.push_back(x);
    }
    switch (o.base) {
      case OP_CCX: for (int k = 0; k < W; k++) c2[k] ^= a[k] & c1[k] & cm[k]; setS(o.q[2], 0); upV(o.q[2]); break;
      case OP_CCZ: break;
      case OP_CSWAP: for (int k = 0; k < W; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= y; c2[k] ^= y; } setS(o.q[1], 0); setS(o.q[2], 0); upV(o.q[1]); upV(o.q[2]); break;
      case OP_CX: for (int k = 0; k < W; k++) c1[k] ^= a[k] & cm[k]; setS(o.q[1], 0); upV(o.q[1]); break;
      case OP_CZ: break;
      case OP_SWAP: for (int k = 0; k < W; k++) { const u64 y = (a[k] ^ c1[k]) & cm[k]; a[k] ^= y; c1[k] ^= y; } { const u8 z0 = szero[o.q[0]], z1 = szero[o.q[1]]; if (!o.hascond && depth == 0) { setS(o.q[0], z1); setS(o.q[1], z0); } else { setS(o.q[0], z0 && z1); setS(o.q[1], z0 && z1); } } upV(o.q[0]); upV(o.q[1]); break;
      case OP_Z: break;
      case OP_X: for (int k = 0; k < W; k++) a[k] ^= cm[k]; setS(o.q[0], 0); upV(o.q[0]); break;
      case OP_R: for (int k = 0; k < W; k++) a[k] &= ~cm[k]; if (!o.hascond && depth == 0) setS(o.q[0], 1); upV(o.q[0]); break;
      case OP_NEG: break;
      case OP_BS0: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] &= ~cm[k]; } break;
      case OP_BS1: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] |= cm[k]; } break;
      case OP_BINV: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] ^= cm[k]; } break;
      case OP_HMR: {
        const u64 base = mix(0xC0FFEE) + i * 0xD1B54A32D192ED03ULL; u64* bb = bp(o.bit);
        for (int k = 0; k < W; k++) { const u64 r = mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (r & cm[k]); }
        if (!o.hascond && depth == 0) setS(o.q[0], 1); upV(o.q[0]);
      } break;
      default: fprintf(stderr, "unknown op %u\n", o.base); return 3;
    }
  }
  double total = 0; for (auto& x : gates) total += x.ex;
  printf("CCX %zu, executed %.1f, simulated in %.0f s\n", gates.size(), total, now() - t0);
  for (size_t s = 0; s < nbin; s += nbin / 40 + 1) {
    int mS = 1 << 20, mV = 1 << 20; for (size_t t = s; t < std::min(nbin, s + nbin / 40 + 1); t++) { mS = std::min(mS, capS[t]); mV = std::min(mV, capV[t]); }
    printf("  ops %10zu..: min free qubits static %4d  by value %4d  (at start: %d / %d)\n", s * BIN, mS, mV, capS[s], capV[s]);
  }
  // reuse candidates
  struct Cd { u32 j, p; float w; };
  std::unordered_map<u64, u32> lastAny, lastUn;
  std::vector<Cd> cds; std::vector<u32> zeroList;
  for (u32 j = 0; j < gates.size(); j++) {
    const G& x = gates[j];
    if (x.zero) { zeroList.push_back(j); continue; }
    auto ia = lastAny.find(x.h);
    if (ia != lastAny.end()) {
      u32 p = ia->second;
      bool ok = gates[p].uncond;
      if (!ok) { auto iu = lastUn.find(x.h); if (iu != lastUn.end()) { p = iu->second; ok = true; } }
      if (ok && x.ex > 0) cds.push_back({j, p, x.ex});
    }
    lastAny[x.h] = j;
    if (x.uncond) lastUn[x.h] = j;
  }
  double all = 0; for (auto& c : cds) all += c.w;
  printf("reuse candidates %zu, executed paid if all served %.1f\n", cds.size(), all);
  std::sort(cds.begin(), cds.end(), [&](const Cd& x, const Cd& y) {
    const double lx = (double)(gates[x.j].op - gates[x.p].op) / BIN + 1.0, ly = (double)(gates[y.j].op - gates[y.p].op) / BIN + 1.0;
    return lx / x.w < ly / y.w; });
  FILE* out = fopen(argv[4], "w");
  for (int mode = 0; mode < 2; mode++) {
    for (int margin : {0, 2, 8}) {
      std::vector<int> slack(nbin); for (size_t t = 0; t < nbin; t++) { const int c = mode ? capV[t] : capS[t]; slack[t] = (c >= (1 << 20) ? 0 : c) - margin; }
      SegTree T; T.build(slack);
      double got = 0; u64 n = 0; double bylen[5] = {0};
      for (auto& c : cds) {
        const int l = (int)(gates[c.p].op / BIN), r = (int)(gates[c.j].op / BIN);
        if (T.query(1, 0, T.n - 1, l, r) < 1) continue;
        T.add(1, 0, T.n - 1, l, r, -1); got += c.w; n++;
        const u64 len = gates[c.j].op - gates[c.p].op;
        bylen[len <= 10000 ? 0 : len <= 100000 ? 1 : len <= 1000000 ? 2 : len <= 10000000 ? 3 : 4] += c.w;
        if (mode == 0 && margin == 2) fprintf(out, "R %" PRIu64 " %" PRIu64 " %.4f %u %u %u\n", gates[c.p].op, gates[c.j].op, c.w, gates[c.j].q0, gates[c.j].q1, gates[c.j].q2);
      }
      printf("capacity %s margin %d: served gates %" PRIu64 ", executed paid saved %.1f  (by gap <=1e4 %.0f, <=1e5 %.0f, <=1e6 %.0f, <=1e7 %.0f, more %.0f)\n",
             mode ? "by-value" : "static ", margin, n, got, bylen[0], bylen[1], bylen[2], bylen[3], bylen[4]);
    }
  }
  double zx = 0; for (u32 j : zeroList) { zx += gates[j].ex; fprintf(out, "Z %" PRIu64 " %.4f %u %u %u\n", gates[j].op, gates[j].ex, gates[j].q0, gates[j].q1, gates[j].q2); }
  printf("CCX with identically zero product on these lanes: %zu (executed %.1f)\n", zeroList.size(), zx);
  fclose(out);
  return 0;
}
