// slice (own tool, w_push34): why are some products always zero?  Exact simulation over 4096 valid lanes;
// records every write in a window, then prints the backward history of queried qubits at queried ops,
// with an "all zero on all lanes" mark after each write.  usage: slice circuit.kmb antilog weights zlist.tsv lo hi
#include "kmbm.h"
#include <algorithm>
#include <cinttypes>
#include <set>

static const int W = 64, LANES = 64 * W;
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };
struct Rec { u32 op; u8 type, hc, depth, z; u32 q[3]; u32 cond; };   // z bits: operand i all zero after the op
struct ZG { u64 op; double ex; u32 a, b, t; u8 az = 0, bz = 0; };

static const char* nm(u8 t) {
  switch (t) { case OP_CCX: return "CCX"; case OP_CX: return "CX"; case OP_X: return "X"; case OP_SWAP: return "SWAP"; case OP_CSWAP: return "CSWAP"; case OP_R: return "R"; case OP_HMR: return "HMR"; default: return "?"; }
}

int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage\n"); return 1; }
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq;
  const u64 lo = strtoull(argv[5], 0, 10), hi = strtoull(argv[6], 0, 10);
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[3], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  std::vector<ZG> Z;
  { FILE* f = fopen(argv[4], "r"); char tag; u64 op; double ex; u32 a, b, t; while (fscanf(f, " %c %" SCNu64 " %lf %u %u %u", &tag, &op, &ex, &a, &b, &t) == 6) { ZG z; z.op = op; z.ex = ex; z.a = a; z.b = b; z.t = t; Z.push_back(z); } fclose(f); }
  std::sort(Z.begin(), Z.end(), [](const ZG& x, const ZG& y) { return x.op < y.op; });
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  printf("nq %u, syndrome qubits %zu, E bits %zu, zero gates listed %zu\n", NQ, sq.size(), eb.size(), Z.size());
  std::vector<u64> q((size_t)NQ * W, 0), b((size_t)(K.nb + 16) * W, 0), syn(sq.size() * (size_t)W), mk(eb.size() * (size_t)W);
  Rng g{mix(0x5EED2027ULL)};
  for (auto& v : mk) v = g.next();
  std::vector<u32> pos; std::vector<u8> used(4095, 0);
  std::vector<int> kcount(80, 0);
  for (int s = 0; s < LANES; s++) {
    int k; { const double u = (g.next() >> 11) * (1.0 / 9007199254740992.0); k = 0; while (k + 1 < (int)cdf.size() && u > cdf[k]) k++; }
    kcount[std::min(k, 79)]++;
    const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
    pos.clear();
    while ((int)pos.size() < k) { const u32 p = g.below(4095); if (!used[p]) { used[p] = 1; pos.push_back(p); } }
    u32 S[70] = {0};
    for (u32 p : pos) { used[p] = 0; const u32 v = 1 + g.below(4095); u32 e = (lg[v] + p) % 4095; for (int i = 0; i < 70; i++) { S[i] ^= alog[e]; e += p; if (e >= 4095) e -= 4095; } }
    for (int i = 0; i < 70; i++) for (int bb = 0; bb < 12; bb++) if ((S[i] >> bb) & 1) syn[(size_t)(i * 12 + bb) * W + w] |= bit;
  }
  printf("weight histogram of lanes:"); for (int k = 0; k < 80; k++) if (kcount[k]) printf(" %d:%d", k, kcount[k]); printf("\n");
  for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
  for (size_t k = 0; k < eb.size(); k++) memcpy(&b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
  std::vector<Rec> recs; recs.reserve(30000000);
  std::vector<std::vector<u32>> byQ(NQ);
  u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
  std::vector<std::vector<u64>> stk; int depth = 0;
  KDec d(K); KOp o; size_t zi = 0;
  auto bp = [&](u32 bb) { return &b[(size_t)bb * W]; };
  auto allz = [&](u32 w) { const u64* p = &q[(size_t)w * W]; u64 v = 0; for (int k = 0; k < W; k++) v |= p[k]; return v == 0; };
  while (d.next(o)) {
    const u64 i = d.i - 1;
    if (i > hi) break;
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
    while (zi < Z.size() && Z[zi].op < i) zi++;
    if (zi < Z.size() && Z[zi].op == i && o.base == OP_CCX) { Z[zi].az = allz(o.q[0]); Z[zi].bz = allz(o.q[1]); }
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
      default: fprintf(stderr, "unknown op %u\n", o.base); return 3;
    }
    if (i >= lo) {
      u32 tg[2]; int nt = 0;
      switch (o.base) {
        case OP_CCX: tg[nt++] = o.q[2]; break;
        case OP_CX: tg[nt++] = o.q[1]; break;
        case OP_X: case OP_R: case OP_HMR: tg[nt++] = o.q[0]; break;
        case OP_SWAP: tg[nt++] = o.q[0]; tg[nt++] = o.q[1]; break;
        case OP_CSWAP: tg[nt++] = o.q[1]; tg[nt++] = o.q[2]; break;
        default: break;
      }
      if (nt) {
        Rec r{}; r.op = (u32)i; r.type = o.base; r.hc = o.hascond; r.depth = (u8)std::min(depth, 255); r.cond = o.cond; memcpy(r.q, o.q, 12);
        for (int j = 0; j < o.nq; j++) if (allz(o.q[j])) r.z |= 1 << j;
        const u32 id = (u32)recs.size(); recs.push_back(r);
        for (int j = 0; j < nt; j++) byQ[tg[j]].push_back(id);
      }
    }
  }
  printf("recorded writes %zu\n", recs.size());
  // which operand is zero, per cluster
  { u64 last = 0; int n = 0, az = 0, bz = 0, both = 0; u32 a0 = 0; u64 start = 0;
    auto flush = [&]() { if (n) printf("cluster at %" PRIu64 " (control %u): %d gates, first operand zero %d, second zero %d, neither %d\n", start, a0, n, az, bz, n - az - bz + both); };
    for (auto& z : Z) { if (n && z.op - last > 2000) { flush(); n = az = bz = both = 0; } if (!n) { start = z.op; a0 = z.a; } n++; az += z.az; bz += z.bz; both += z.az && z.bz; last = z.op; }
    flush(); }
  // backward histories
  std::set<std::pair<u32, u32>> seen; int lines = 0;
  auto prevIdx = [&](u32 qq, u64 before) -> int {
    const auto& v = byQ[qq]; auto it = std::lower_bound(v.begin(), v.end(), before, [&](u32 id, u64 t) { return recs[id].op < t; });
    return it == v.begin() ? -1 : (int)(it - v.begin()) - 1; };
  auto walk = [&](auto&& self, u32 qq, u64 before, int dep, int maxw) -> void {
    std::string ind(2 * (4 - dep), ' ');
    int n = 0; u32 cur = qq; u64 t = before;
    while (n < maxw && lines < 6000) {
      int k = prevIdx(cur, t); if (k < 0) { printf("%sq%u: no earlier write in window\n", ind.c_str(), cur); lines++; return; }
      const u32 id = byQ[cur][k]; const Rec& r = recs[id];
      if (!seen.insert({id, cur}).second) { printf("%sq%u: (history from op %u already shown)\n", ind.c_str(), cur, r.op); lines++; return; }
      printf("%s%u %s", ind.c_str(), r.op, nm(r.type));
      const int nq = r.type == OP_CCX || r.type == OP_CSWAP ? 3 : r.type == OP_CX || r.type == OP_SWAP ? 2 : 1;
      for (int j = 0; j < nq; j++) printf(" q%u%s", r.q[j], (r.z >> j) & 1 ? "(0)" : "");
      if (r.hc) printf(" [cond %s%u]", (r.cond >> 31) ? "!" : "", r.cond & 0x7fffffffu);
      if (r.depth) printf(" [depth %u]", r.depth);
      printf("  <- q%u\n", cur); lines++; n++;
      if ((r.type == OP_R || r.type == OP_HMR) && !r.hc && !r.depth) return;
      if (dep > 0) {
        if (r.type == OP_CCX) { self(self, r.q[0], r.op, dep - 1, maxw / 2 + 2); self(self, r.q[1], r.op, dep - 1, maxw / 2 + 2); }
        else if (r.type == OP_CX) self(self, r.q[0], r.op, dep - 1, maxw / 2 + 2);
        else if (r.type == OP_CSWAP) self(self, r.q[0], r.op, dep - 1, maxw / 2 + 2);
      }
      t = r.op;
      if (r.type == OP_SWAP && !r.hc && !r.depth) cur = r.q[0] == cur ? r.q[1] : r.q[0];
    }
  };
  // one query per (cluster control) and, for the first cluster, both operands
  std::vector<std::pair<u32, u64>> queries;
  { u64 last = 0; u32 prevCtl = ~0u; for (auto& z : Z) { const u32 ctl = z.az || !z.bz ? z.a : z.b; if (ctl != prevCtl) { queries.push_back({ctl, z.op}); if (queries.size() == 1) queries.push_back({z.b, z.op}); prevCtl = ctl; } last = z.op; } }
  for (auto& [qq, t] : queries) {
    if (t < lo || t > hi) continue;
    printf("=== history of q%u before op %" PRIu64 "\n", qq, t);
    walk(walk, qq, t, 3, 14);
    if (lines >= 6000) break;
  }
  return 0;
}
