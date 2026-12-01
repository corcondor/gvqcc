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
  if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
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
  std::vector<u64> tg; for (int a = 5; a < argc; a++) tg.push_back(strtoull(argv[a], 0, 10));
  std::sort(tg.begin(), tg.end());
  const int NTG = (int)tg.size();
  const int CW = (NQ + 1 + 63) / 64;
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
    auto testAll = [&](u64 i) {
      bool any = false; { std::lock_guard<std::mutex> lk(mu); for (int j = 0; j < NTG; j++) if (have[j] && !found[j]) any = true; }
      if (!any) return;
      std::fill(piv.begin(), piv.end(), -1); bx.clear(); bc.clear();
      for (u32 s = 0; s < NQ; s++) add(&q[(size_t)s * W], s);
      add(ones.data(), NQ);
      for (int j = 0; j < NTG; j++) if (have[j]) {
        { std::lock_guard<std::mutex> lk(mu); if (found[j]) continue; }
        std::vector<u64> x(&val[(size_t)j * W], &val[(size_t)j * W] + W), c(CW, 0);
        if (reduce(x.data(), c.data()) < 0) {
          std::lock_guard<std::mutex> lk(mu);
          if (found[j]) continue;
          found[j] = 1;
          std::vector<u32> sup; for (u32 s = 0; s < NQ; s++) if ((c[s >> 6] >> (s & 63)) & 1) sup.push_back(s);
          fprintf(fo, "HIT %" PRIu64 " at %" PRIu64 " const %d nsup %zu sup", tg[j], i, (int)((c[NQ >> 6] >> (NQ & 63)) & 1), sup.size());
          for (u32 s : sup) fprintf(fo, " %u", s);
          fprintf(fo, "\n"); fflush(fo);
          printf("HIT %" PRIu64 " at %" PRIu64 " (+%" PRIu64 ") nsup %zu (%.0fs)\n", tg[j], i, i - tg[j], sup.size(), now() - t0); fflush(stdout);
        }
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
          if (th < NTG && tg[th] == i) { memcpy(&val[(size_t)th * W], a, 8 * W); have[th] = 1; }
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
  for (int j = 0; j < NTG; j++) if (!found[j]) fprintf(fo, "MISS %" PRIu64 "\n", tg[j]);
  fclose(fo);
  printf("done: %" PRIu64 " span-change points per thread (%.0fs)\n", nPoints, now() - t0);
  return 0;
}
