// wfun (own tool, w_push34): weight-function relocation.  A measured flag that depends only on the error weight can be
// paid for free if, at some later time, it lies in the span of 1, d_i and d_i*d_j where every d is a wire whose value
// depends only on the weight (Z and CZ cost nothing).  usage:
// wfun in.kmb batches.bin weights.bin out.txt hmr_op [hmr_op ...]     (stratified lanes, weights 18..35)
#include "kmbm.h"
#include <algorithm>
#include <cinttypes>
#include <chrono>
#include <map>
#include <unordered_map>

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static const int NCLS = 18, W = 64;

int main(int argc, char** argv) {
  if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq, NB = K.nb;
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  FILE* fi = fopen(argv[2], "rb"); u32 NBATCH = 0; if (!fi || fread(&NBATCH, 4, 1, fi) != 1 || (int)NBATCH != W) return 2;
  std::vector<u64> q((size_t)NQ * W, 0), bits((size_t)(NB + 16) * W, 0);
  for (int b = 0; b < W; b++) {
    std::vector<u64> rec(sq.size() + eb.size() + 1);
    if (fread(rec.data(), 8, rec.size(), fi) != rec.size()) return 2;
    for (size_t k = 0; k < sq.size(); k++) q[(size_t)sq[k] * W + b] = rec[k];
    for (size_t k = 0; k < eb.size(); k++) bits[(size_t)eb[k] * W + b] = rec[sq.size() + k];
  }
  fclose(fi);
  std::vector<u8> wt(64 * W); { FILE* f = fopen(argv[3], "rb"); if (!f || fread(wt.data(), 1, wt.size(), f) != wt.size()) return 2; fclose(f); }
  u64 M[NCLS][W]; int cnt[NCLS]; memset(M, 0, sizeof(M)); memset(cnt, 0, sizeof(cnt));
  for (int s = 0; s < 64 * W; s++) { const int c = wt[s] - 18; if (c < 0 || c >= NCLS) { fprintf(stderr, "weight %d out of range\n", wt[s]); return 2; } M[c][s >> 6] |= 1ULL << (s & 63); cnt[c]++; }
  std::vector<u64> tg; for (int a = 5; a < argc; a++) tg.push_back(strtoull(argv[a], 0, 10));
  std::sort(tg.begin(), tg.end());
  const int NTG = (int)tg.size();
  // class vector of a lane vector; returns -1 when it is not constant inside some weight class
  auto cvec = [&](const u64* x) -> i32 {
    u32 r = 0;
    for (int c = 0; c < NCLS; c++) { int a = 0; for (int k = 0; k < W; k++) a += __builtin_popcountll(x[k] & M[c][k]); if (a == cnt[c]) r |= 1u << c; else if (a != 0) return -1; }
    return (i32)r;
  };
  const u32 ALL = (1u << NCLS) - 1;
  std::vector<i32> fvec(NTG, -2); std::vector<u8> have(NTG, 0), done(NTG, 0);
  std::vector<u64> val((size_t)NTG * W, 0);
  struct Res { u64 first = 0, last = 0, n = 0, bestT = 0; int bestTerms = 1 << 30; std::string best; };
  std::vector<Res> res(NTG);
  struct Cost { int c = 1 << 30; u64 t = 0; std::string d; int nd = 0; };
  std::vector<Cost> cost(NTG);
  u64 sumD = 0, maxD = 0, maxDt = 0;
  std::vector<u64> top(W, ~0ULL), cm(W); std::vector<std::vector<u64>> stk;
  std::vector<u8> dirty(NQ, 0); u64 nd = 0, points = 0, validPts = 0; KDec d(K); KOp o; int th = 0;
  auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
  auto testPoint = [&](u64 i) {
    bool any = false; for (int j = 0; j < NTG; j++) if (have[j] && fvec[j] >= 0) any = true;
    if (!any) return;
    std::map<u32, u32> uniq;  // class vector -> wire
    for (u32 s = 0; s < NQ; s++) { const i32 v = cvec(&q[(size_t)s * W]); if (v > 0 && (u32)v != ALL && !uniq.count((u32)v)) uniq[(u32)v] = s; }
    struct Cand { u32 vec; int type, a, b; };  // type 0 const, 1 wire, 2 product
    std::vector<Cand> cand; cand.push_back({ALL, 0, 0, 0});
    std::vector<std::pair<u32, u32>> dl(uniq.begin(), uniq.end());
    for (auto& p : dl) cand.push_back({p.first, 1, (int)p.second, 0});
    for (size_t a = 0; a < dl.size(); a++) for (size_t b = a + 1; b < dl.size(); b++) cand.push_back({dl[a].first & dl[b].first, 2, (int)dl[a].second, (int)dl[b].second});
    std::vector<u32> bv(NCLS, 0), bm(NCLS, 0); std::vector<int> pivId(NCLS, -1); int np = 0;
    auto reduce = [&](u32 v, u32& m) { m = 0; for (int p = NCLS - 1; p >= 0; p--) if ((v >> p) & 1) { if (!bv[p]) return p; v ^= bv[p]; m ^= bm[p]; } return -1; };
    for (size_t c = 0; c < cand.size(); c++) {
      u32 m = 0; u32 v = cand[c].vec;
      int p = NCLS - 1; bool placed = false;
      for (; p >= 0; p--) if ((v >> p) & 1) { if (!bv[p]) { placed = true; break; } v ^= bv[p]; m ^= bm[p]; }
      if (placed) { pivId[np] = (int)c; bv[p] = v; bm[p] = m ^ (1u << np); np++; }
    }
    validPts++;
    sumD += dl.size(); const bool newMax = dl.size() > maxD; if (newMax) { maxD = dl.size(); maxDt = i; }
    const bool doCost = newMax || validPts % 300 == 0;
    auto redfull = [&](u32 v) { for (int p = NCLS - 1; p >= 0; p--) if (((v >> p) & 1) && bv[p]) v ^= bv[p]; return v; };
    struct Mono { int cost; std::string desc; };
    std::unordered_map<u32, Mono> mono;  // residual class vector -> cheapest monomial
    bool monoBuilt = false;
    auto buildMono = [&]() {
      monoBuilt = true;
      const size_t n = std::min<size_t>(dl.size(), 36);
      auto addM = [&](u32 vec, int cost, const std::string& desc) { const u32 r = redfull(vec); if (!r) return; auto it = mono.find(r); if (it == mono.end() || it->second.cost > cost) mono[r] = {cost, desc}; };
      for (size_t a = 0; a < n; a++) for (size_t b = a + 1; b < n; b++) for (size_t c = b + 1; c < n; c++) {
        const u32 v3 = dl[a].first & dl[b].first & dl[c].first;
        addM(v3, 1, "CCZ" + std::to_string(dl[a].second) + "," + std::to_string(dl[b].second) + "," + std::to_string(dl[c].second));
        for (size_t e = c + 1; e < n; e++) addM(v3 & dl[e].first, 2, "AND4(" + std::to_string(dl[a].second) + "," + std::to_string(dl[b].second) + "," + std::to_string(dl[c].second) + "," + std::to_string(dl[e].second) + ")");
      }
    };
    for (int j = 0; j < NTG; j++) {
      if (!have[j] || fvec[j] < 0 || tg[j] >= i) continue;
      u32 m = 0; u32 v = (u32)fvec[j];
      int p = NCLS - 1; bool fail = false;
      for (; p >= 0; p--) if ((v >> p) & 1) { if (!bv[p]) { fail = true; break; } v ^= bv[p]; m ^= bm[p]; }
      if (fail) {
        if (!doCost) continue;
        if (!monoBuilt) buildMono();
        const u32 fr = redfull((u32)fvec[j]);
        int best = 1 << 30; std::string bd;
        auto it1 = mono.find(fr);
        if (it1 != mono.end()) { best = it1->second.cost; bd = it1->second.desc; }
        for (auto& kv : mono) {
          auto it2 = mono.find(fr ^ kv.first);
          if (it2 != mono.end() && kv.second.cost + it2->second.cost < best) { best = kv.second.cost + it2->second.cost; bd = kv.second.desc + " + " + it2->second.desc; }
        }
        if (best < cost[j].c) { cost[j] = {best, i, bd, (int)dl.size()}; }
        continue;
      }
      Res& r = res[j]; if (!r.n) r.first = i; r.last = i; r.n++;
      std::string s; int terms = 0;
      for (int k = 0; k < np; k++) if ((m >> k) & 1) {
        const Cand& c = cand[pivId[k]]; terms++;
        if (c.type == 0) s += " NEG"; else if (c.type == 1) s += " Z" + std::to_string(c.a); else s += " CZ" + std::to_string(c.a) + "," + std::to_string(c.b);
      }
      if (terms < r.bestTerms) { r.bestTerms = terms; r.bestT = i; r.best = s; }
    }
  };
  while (d.next(o)) {
    const u64 i = d.i - 1;
    if (stk.empty() && i > tg[0] && nd && !(o.base == OP_POP && !(o.op & 128))) { testPoint(i); points++; for (u32 s = 0; s < NQ; s++) dirty[s] = 0; nd = 0; }
    if (o.base == OP_POP) {
      if (o.op & 128) { stk.push_back(top); const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= b[k] ^ inv; }
      else if (!stk.empty()) { top = stk.back(); stk.pop_back(); }
      continue;
    }
    if (o.hascond) { const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (b[k] ^ inv); }
    else cm = top;
    u64* a = &q[(size_t)o.q[0] * W]; u64* c1 = &q[(size_t)o.q[1] * W]; u64* c2 = &q[(size_t)o.q[2] * W]; u64* bb = bp(o.bit);
    u64 any = 0, all = ~0ULL; for (int k = 0; k < W; k++) { any |= cm[k]; all &= cm[k]; }
    auto mark = [&](u32 w) { if (!dirty[w]) { dirty[w] = 1; nd++; } };
    switch (o.base) {
      case OP_CCX: for (int k = 0; k < W; k++) c2[k] ^= a[k] & c1[k] & cm[k]; if (any) mark(o.q[2]); break;
      case OP_CCZ: case OP_CZ: case OP_Z: case OP_NEG: break;
      case OP_CSWAP: for (int k = 0; k < W; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= y; c2[k] ^= y; } if (any) { mark(o.q[1]); mark(o.q[2]); } break;
      case OP_CX: for (int k = 0; k < W; k++) c1[k] ^= a[k] & cm[k]; if (any && all != ~0ULL) mark(o.q[1]); break;
      case OP_SWAP: for (int k = 0; k < W; k++) { const u64 y = (a[k] ^ c1[k]) & cm[k]; a[k] ^= y; c1[k] ^= y; } if (any && all != ~0ULL) { mark(o.q[0]); mark(o.q[1]); } break;
      case OP_X: for (int k = 0; k < W; k++) a[k] ^= cm[k]; if (any && all != ~0ULL) mark(o.q[0]); break;
      case OP_R: for (int k = 0; k < W; k++) a[k] &= ~cm[k]; if (any) mark(o.q[0]); break;
      case OP_BS0: for (int k = 0; k < W; k++) bb[k] &= ~cm[k]; break;
      case OP_BS1: for (int k = 0; k < W; k++) bb[k] |= cm[k]; break;
      case OP_BINV: for (int k = 0; k < W; k++) bb[k] ^= cm[k]; break;
      case OP_HMR: {
        while (th < NTG && tg[th] < i) th++;
        const bool isT = th < NTG && tg[th] == i;
        if (isT) { memcpy(&val[(size_t)th * W], a, 8 * W); have[th] = 1; fvec[th] = cvec(a);
          printf("target %" PRIu64 ": class vector %s", tg[th], fvec[th] >= 0 ? "ok" : "NOT constant within a weight class"); if (fvec[th] >= 0) { printf(" ones at weights:"); for (int c = 0; c < NCLS; c++) if ((fvec[th] >> c) & 1) printf(" %d", c + 18); } printf("\n"); fflush(stdout); }
        for (int k = 0; k < W; k++) {
          u64 z = 0x9E3779B97F4A7C15ULL * (i + 1) + 0xD1B54A32D192ED03ULL * (u64)(k + 1);
          z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; z ^= z >> 31;
          const u64 r = isT ? 0 : z;
          a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (r & cm[k]);
        }
        if (any) mark(o.q[0]);
      } break;
      default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
    }
  }
  for (int j = 0; j < NTG; j++) {
    const Res& r = res[j];
    if (fvec[j] < 0) { printf("target %" PRIu64 ": flag is not a function of the weight (not handled)\n", tg[j]); continue; }
    if (!r.n) {
      if (cost[j].c < (1 << 30)) printf("target %" PRIu64 ": no free realisation; cheapest with extra Toffolis: %d at op %" PRIu64 " (weight-determined wires then: %d): %s\n", tg[j], cost[j].c, cost[j].t, cost[j].nd, cost[j].d.c_str());
      else printf("target %" PRIu64 ": nothing reachable with up to two extra monomials\n", tg[j]);
      continue;
    }
    printf("HIT %" PRIu64 ": %" PRIu64 " of %" PRIu64 " test points; first %" PRIu64 " last %" PRIu64 "; fewest terms %d at op %" PRIu64 ":%s\n", tg[j], r.n, validPts, r.first, r.last, r.bestTerms, r.bestT, r.best.c_str());
  }
  printf("weight-determined unique wires per point: max %" PRIu64 " at op %" PRIu64 ", mean %.2f\n", maxD, maxDt, validPts ? (double)sumD / validPts : 0.0);
  printf("done (%.0fs), %" PRIu64 " points\n", now() - t0, points);
  return 0;
}
