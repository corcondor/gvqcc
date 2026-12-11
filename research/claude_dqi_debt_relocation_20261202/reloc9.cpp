// reloc8 (own tool; reloc5 with random outcomes for every measurement except the targets): exhaustive linear search.  The span of the wire values (plus constant) can only change at
// a Toffoli-like op, a measurement/reset or a classically conditioned write, so testing right before every such op
// covers every point of the circuit.  usage: reloc5 in.kmb batches.bin nthreads out.txt hmr_op [hmr_op ...]
#include "kmbm.h"
#include <thread>
#include <mutex>
#include <chrono>
#include <cinttypes>
#include <algorithm>

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage: reloc9 kmb batches nthreads out weights.bin hmr_op...\n"); return 1; }
  const double t0 = now();
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq, NB = K.nb;
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  FILE* fi = fopen(argv[2], "rb"); u32 NBATCH = 0; if (!fi || fread(&NBATCH, 4, 1, fi) != 1) return 2;
  const int W = (int)NBATCH;
  std::vector<u64> synIn(sq.size() * W), mIn(eb.size() * W);
  for (int b = 0; b < W; b++) {
    std::vector<u64> rec(sq.size() + eb.size() + 1);
    if (fread(rec.data(), 8, rec.size(), fi) != rec.size()) return 2;
    for (size_t k = 0; k < sq.size(); k++) synIn[k * W + b] = rec[k];
    for (size_t k = 0; k < eb.size(); k++) mIn[k * W + b] = rec[sq.size() + k];
  }
  fclose(fi);
  const int NT = atoi(argv[3]);
  const int NCLS = 18;
  std::vector<u8> wt(64 * W); { FILE* f = fopen(argv[5], "rb"); if (!f || fread(wt.data(), 1, wt.size(), f) != wt.size()) return 2; fclose(f); }
  std::vector<std::vector<u64>> E(NCLS, std::vector<u64>(W, 0)); std::vector<int> cnt(NCLS, 0);
  for (int s2 = 0; s2 < 64 * W; s2++) { const int c = wt[s2] - 18; if (c < 0 || c >= NCLS) { fprintf(stderr, "weight out of range\n"); return 2; } E[c][s2 >> 6] |= 1ULL << (s2 & 63); cnt[c]++; }
  auto cvec = [&](const u64* x) -> i32 { u32 r = 0; for (int c = 0; c < NCLS; c++) { int a = 0; for (int k = 0; k < W; k++) a += __builtin_popcountll(x[k] & E[c][k]); if (a == cnt[c]) r |= 1u << c; else if (a != 0) return -1; } return (i32)r; };
  struct Rec { u64 t; std::vector<u32> ker; };
  std::vector<Rec> recs; std::mutex recMu;
  std::vector<u64> tg; for (int a = 6; a < argc; a++) tg.push_back(strtoull(argv[a], 0, 10));
  std::sort(tg.begin(), tg.end());
  const int NTG = (int)tg.size();
  std::vector<i32> fvec(NTG, -2);
  const int CW = (NQ + 1 + NCLS + 63) / 64;
  std::vector<u8> found(NTG, 0); std::mutex mu;
  FILE* fo = fopen(argv[4], "w");
  u64 nPoints = 0;
  auto worker = [&](int tid) {
    std::vector<u64> q((size_t)NQ * W, 0), bits((size_t)(NB + 16) * W, 0), top(W, ~0ULL), cm(W), val((size_t)NTG * W, 0);
    for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &synIn[k * W], 8 * W);
    for (size_t k = 0; k < eb.size(); k++) memcpy(&bits[(size_t)eb[k] * W], &mIn[k * W], 8 * W);
    std::vector<std::vector<u64>> stk; std::vector<u8> have(NTG, 0);
    std::vector<i32> piv(64 * W); std::vector<u64> bx, bc, v(W), cv(CW), ones(W, ~0ULL);
    bx.reserve((size_t)(NQ + 1) * W); bc.reserve((size_t)(NQ + 1) * CW);
    auto reduce = [&](u64* x, u64* c) -> int {
      int w0 = 0;
      for (;;) {
        while (w0 < W && !x[w0]) w0++;
        if (w0 == W) return -1;
        const int p = 64 * w0 + __builtin_ctzll(x[w0]);
        const i32 r = piv[p];
        if (r < 0) return p;
        const u64* y = &bx[(size_t)r * W]; for (int k = w0; k < W; k++) x[k] ^= y[k];
        const u64* z = &bc[(size_t)r * CW]; for (int k = 0; k < CW; k++) c[k] ^= z[k];
      }
    };
    auto add = [&](const u64* vin, u32 tag) {
      memcpy(v.data(), vin, 8 * W); std::fill(cv.begin(), cv.end(), 0); cv[tag >> 6] |= 1ULL << (tag & 63);
      const int p = reduce(v.data(), cv.data());
      if (p >= 0) { piv[p] = (i32)(bx.size() / W); bx.insert(bx.end(), v.begin(), v.end()); bc.insert(bc.end(), cv.begin(), cv.end()); }
    };
    std::vector<u8> stored(NTG, 0); std::vector<u32> lastKer; bool haveLast = false;
    auto testAll = [&](u64 i) {
      bool anyT = false, force = false; for (int j = 0; j < NTG; j++) if (have[j]) { anyT = true; if (!stored[j]) force = true; }
      if (!anyT) return;
      std::fill(piv.begin(), piv.end(), -1); bx.clear(); bc.clear();
      for (u32 s = 0; s < NQ; s++) add(&q[(size_t)s * W], s);
      add(ones.data(), NQ);
      std::vector<u32> ker;
      for (int k = 0; k < NCLS; k++) {
        const u32 tag = NQ + 1 + (u32)k;
        memcpy(v.data(), E[k].data(), 8 * W); std::fill(cv.begin(), cv.end(), 0); cv[tag >> 6] |= 1ULL << (tag & 63);
        const int p = reduce(v.data(), cv.data());
        if (p >= 0) { piv[p] = (i32)(bx.size() / W); bx.insert(bx.end(), v.begin(), v.end()); bc.insert(bc.end(), cv.begin(), cv.end()); }
        else { u32 m = 0; for (int kk = 0; kk < NCLS; kk++) { const u32 t2 = NQ + 1 + (u32)kk; if ((cv[t2 >> 6] >> (t2 & 63)) & 1) m |= 1u << kk; } ker.push_back(m); }
      }
      std::sort(ker.begin(), ker.end());
      if (force || !haveLast || ker != lastKer) {
        { std::lock_guard<std::mutex> lk(recMu); recs.push_back({i, ker}); }
        lastKer = ker; haveLast = true; for (int j = 0; j < NTG; j++) if (have[j]) stored[j] = true;
      }
    };
    u64 counter = 0; bool dirty = false; KDec d(K); KOp o; int th = 0;
    auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
    while (d.next(o)) {
      const u64 i = d.i - 1;
      if (o.base == OP_POP) {
        if (o.op & 128) { stk.push_back(top); const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= b[k] ^ inv; }
        else if (!stk.empty()) { top = stk.back(); stk.pop_back(); }
        continue;
      }
      if (o.hascond) { const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (b[k] ^ inv); }
      else cm = top;
      const bool writes = o.base == OP_X || o.base == OP_CX || o.base == OP_CCX || o.base == OP_SWAP || o.base == OP_CSWAP || o.base == OP_R || o.base == OP_HMR;
      if (writes && i > tg[0]) {
        u64 any = 0, all = ~0ULL; for (int k = 0; k < W; k++) { any |= cm[k]; all &= cm[k]; }
        const bool changes = any && (o.base == OP_CCX || o.base == OP_CSWAP || o.base == OP_R || o.base == OP_HMR || all != ~0ULL);
        if (changes) {
          if (dirty && stk.empty()) { if (counter % NT == (u64)tid) { testAll(i); if (tid == 0) nPoints++; } counter++; dirty = false; }
        }
        if (changes) dirty = true;
      }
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
          while (th < NTG && tg[th] < i) th++;
          if (th < NTG && tg[th] == i) { memcpy(&val[(size_t)th * W], a, 8 * W); have[th] = 1; stored[th] = 0; const i32 fv = cvec(a); { std::lock_guard<std::mutex> lk(mu); fvec[th] = fv; } }
          const bool isT = th < NTG && tg[th] == i;
          for (int k = 0; k < W; k++) {
            u64 z = 0x9E3779B97F4A7C15ULL * (i + 1) + 0xD1B54A32D192ED03ULL * (u64)(k + 1);
            z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; z ^= z >> 31;
            const u64 r = isT ? 0 : z;
            a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (r & cm[k]);
          }
        } break;
        default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
      }
    }
    if (tid == 0) testAll(K.nops);
  };
  std::vector<std::thread> thr; for (int t = 0; t < NT; t++) thr.emplace_back(worker, t);
  for (auto& t : thr) t.join();
  std::sort(recs.begin(), recs.end(), [](const Rec& a, const Rec& b) { return a.t < b.t; });
  printf("records %zu\n", recs.size());
  for (int j = 0; j < NTG; j++) {
    if (fvec[j] < 0) { printf("target %" PRIu64 ": not a weight-class function\n", tg[j]); fprintf(fo, "NOCLASS %" PRIu64 "\n", tg[j]); continue; }
    u32 bv[18] = {0}; int dim = 0; u64 covered = 0; bool cov = false; u64 firstDim = 0;
    auto insert = [&](u32 m) { for (int p = NCLS - 1; p >= 0; p--) if ((m >> p) & 1) { if (!bv[p]) { bv[p] = m; dim++; return; } m ^= bv[p]; } };
    auto inSpan = [&](u32 m) { for (int p = NCLS - 1; p >= 0; p--) if ((m >> p) & 1) { if (!bv[p]) return false; m ^= bv[p]; } return true; };
    std::string prog;
    for (auto& r : recs) {
      if (r.t <= tg[j]) continue;
      const int d0 = dim; for (u32 m : r.ker) insert(m);
      if (dim != d0) { char b2[96]; snprintf(b2, sizeof b2, " %" PRIu64 ":%d", r.t - tg[j], dim); if (prog.size() < 600) prog += b2; }
      if (!cov && inSpan((u32)fvec[j])) { cov = true; covered = r.t; }
    }
    printf("target %" PRIu64 " (weights with v=1:", tg[j]); for (int c = 0; c < NCLS; c++) if ((fvec[j] >> c) & 1) printf(" %d", c + 18);
    printf("): cumulative class-function dimension %d of 18 after all later times; %s", dim, cov ? "COVERED" : "NOT covered");
    if (cov) printf(" first at op %" PRIu64 " (+%" PRIu64 ")", covered, covered - tg[j]);
    printf("\n  dimension growth (offset:dim):%s\n", prog.c_str());
    fprintf(fo, "%s %" PRIu64 " %" PRIu64 " dim %d\n", cov ? "COVERED" : "NOT", tg[j], covered, dim);
  }
  fclose(fo);
  printf("done: %" PRIu64 " span-change points per thread (%.0fs)\n", nPoints, now() - t0);
  return 0;
}
