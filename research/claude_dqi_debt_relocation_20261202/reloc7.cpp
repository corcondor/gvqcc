// reloc7 (own tool; reloc6 plus the values present right after the measurement, per target, and counters, w_push34): multi-time search.  The measured value may be const XOR values that wires hold at
// different later times; each term is paid by a free Z at its own time.  Windows of span-change points: the basis
// starts with all wires, then gets every newly written value.  usage:
// reloc6 in.kmb batches.bin nthreads window out.txt hmr_op [hmr_op ...]
#include "kmbm.h"
#include <thread>
#include <mutex>
#include <chrono>
#include <cinttypes>
#include <algorithm>

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq, NB = K.nb;
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  FILE* fi = fopen(argv[2], "rb"); u32 NBATCH = 0; if (!fi || fread(&NBATCH, 4, 1, fi) != 1) return 2;
  const int W = (int)NBATCH, LANES = 64 * W;
  std::vector<u64> synIn(sq.size() * W), mIn(eb.size() * W);
  for (int b = 0; b < W; b++) {
    std::vector<u64> rec(sq.size() + eb.size() + 1);
    if (fread(rec.data(), 8, rec.size(), fi) != rec.size()) return 2;
    for (size_t k = 0; k < sq.size(); k++) synIn[k * W + b] = rec[k];
    for (size_t k = 0; k < eb.size(); k++) mIn[k * W + b] = rec[sq.size() + k];
  }
  fclose(fi);
  const int NT = atoi(argv[3]); const u64 L = strtoull(argv[4], 0, 10); const u64 S = L / 2;
  std::vector<u64> tg; for (int a = 6; a < argc; a++) tg.push_back(strtoull(argv[a], 0, 10));
  std::sort(tg.begin(), tg.end());
  const int NTG = (int)tg.size();
  const u32 MAXTAG = 2 * NQ + 1 + (u32)L + 4;
  const int CW = (MAXTAG + 63) / 64;
  if ((u64)LANES < MAXTAG + 300) { printf("not enough lanes %d for %u columns\n", LANES, MAXTAG); return 2; }
  if (NT * S < L) { printf("threads too few for this window\n"); return 2; }
  std::vector<u8> found(NTG, 0); std::mutex mu;
  FILE* fo = fopen(argv[5], "w");
  auto worker = [&](int tid) {
    std::vector<u64> q((size_t)NQ * W, 0), bits((size_t)(NB + 16) * W, 0), top(W, ~0ULL), cm(W), val((size_t)NTG * W, 0);
    for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &synIn[k * W], 8 * W);
    for (size_t k = 0; k < eb.size(); k++) memcpy(&bits[(size_t)eb[k] * W], &mIn[k * W], 8 * W);
    std::vector<std::vector<u64>> stk; std::vector<u8> have(NTG, 0);
    std::vector<u64> anch((size_t)NTG * NQ * W, 0); std::vector<u64> anchOp(NTG, 0); u64 ntest = 0;
    std::vector<i32> piv(LANES, -1); std::vector<u64> bx, bc, v(W), cv(CW), ones(W, ~0ULL);
    std::vector<std::pair<u32, u64>> tags;  // (wire, op) per column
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
    auto add = [&](const u64* vin, u32 wire, u64 op) {
      if (tags.size() >= MAXTAG) return;
      const u32 tag = (u32)tags.size(); tags.push_back({wire, op});
      memcpy(v.data(), vin, 8 * W); std::fill(cv.begin(), cv.end(), 0); cv[tag >> 6] |= 1ULL << (tag & 63);
      const int p = reduce(v.data(), cv.data());
      if (p >= 0) { piv[p] = (i32)(bx.size() / W); bx.insert(bx.end(), v.begin(), v.end()); bc.insert(bc.end(), cv.begin(), cv.end()); }
    };
    u64 winStart = 0, winOp = 0; bool inWin = false; u64 point = 0; std::vector<u8> dirty(NQ, 0); std::vector<u32> dlist;
    auto test = [&](u64 curOp) {
      for (int j = 0; j < NTG; j++) {
        if (!have[j] || tg[j] >= winOp) continue;
        { std::lock_guard<std::mutex> lk(mu); if (found[j]) continue; }
        const size_t keepB = bx.size(), keepC = bc.size(), keepT = tags.size(); std::vector<i32> pivKeep = piv;
        for (u32 s = 0; s < NQ; s++) add(&anch[(size_t)(j * NQ + s) * W], s, anchOp[j]);
        std::vector<u64> x(&val[(size_t)j * W], &val[(size_t)j * W] + W), c(CW, 0);
        ntest++; const bool miss = reduce(x.data(), c.data()) >= 0;
        if (miss) { bx.resize(keepB); bc.resize(keepC); tags.resize(keepT); piv = pivKeep; continue; }
        std::lock_guard<std::mutex> lk(mu);
        if (found[j]) continue;
        found[j] = 1;
        int cst = 0; std::string s; int n = 0; u64 lo = ~0ULL, hi = 0;
        for (u32 t = 0; t < tags.size(); t++) if ((c[t >> 6] >> (t & 63)) & 1) {
          if (tags[t].first == NQ) { cst = 1; continue; }
          s += " " + std::to_string(tags[t].first) + "@" + std::to_string(tags[t].second); n++; lo = std::min(lo, tags[t].second); hi = std::max(hi, tags[t].second);
        }
        fprintf(fo, "HIT %" PRIu64 " const %d terms %d%s\n", tg[j], cst, n, s.c_str()); fflush(fo);
        printf("HIT %" PRIu64 " const %d terms %d between ops %" PRIu64 " and %" PRIu64 " (%.0fs)\n", tg[j], cst, n, n ? lo : curOp, n ? hi : curOp, now() - t0); fflush(stdout);
        bx.resize(keepB); bc.resize(keepC); tags.resize(keepT); piv = pivKeep;
      }
    };
    auto startWindow = [&](u64 op) {
      std::fill(piv.begin(), piv.end(), -1); bx.clear(); bc.clear(); tags.clear();
      for (u32 s = 0; s < NQ; s++) add(&q[(size_t)s * W], s, op);
      add(ones.data(), NQ, op);
      inWin = true; winStart = point; winOp = op;
    };
    KDec d(K); KOp o; int th = 0;
    auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
    while (d.next(o)) {
      const u64 i = d.i - 1;
      if (stk.empty() && i > tg[0] && !dlist.empty() && !(o.base == OP_POP && !(o.op & 128))) {
        // a span-change point: everything written since the last point is available before op i
        if (inWin) { for (u32 w : dlist) add(&q[(size_t)w * W], w, i); }
        for (u32 w : dlist) dirty[w] = 0; dlist.clear();
        point++;
        if (inWin && (point - winStart == L || point - winStart == S / 2 || point - winStart == S)) test(i);
        if (inWin && point - winStart >= L) inWin = false;
        const u64 k = point / S; if (point % S == 0 && (int)(k % NT) == tid) startWindow(i);
        bool all = true; { std::lock_guard<std::mutex> lk(mu); for (int j = 0; j < NTG; j++) if (!found[j]) all = false; } if (all) break;
      }
      if (o.base == OP_POP) {
        if (o.op & 128) { stk.push_back(top); const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= b[k] ^ inv; }
        else if (!stk.empty()) { top = stk.back(); stk.pop_back(); }
        continue;
      }
      if (o.hascond) { const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (b[k] ^ inv); }
      else cm = top;
      u64* a = &q[(size_t)o.q[0] * W]; u64* c1 = &q[(size_t)o.q[1] * W]; u64* c2 = &q[(size_t)o.q[2] * W]; u64* bb = bp(o.bit);
      u64 any = 0, all = ~0ULL; for (int k = 0; k < W; k++) { any |= cm[k]; all &= cm[k]; }
      auto mark = [&](u32 w) { if (!dirty[w]) { dirty[w] = 1; dlist.push_back(w); } };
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
          const bool isT = th < NTG && tg[th] == i; if (isT) { memcpy(&val[(size_t)th * W], a, 8 * W); have[th] = 1; }
          for (int k = 0; k < W; k++) { a[k] &= ~cm[k]; bb[k] &= ~cm[k]; }
          if (isT) { memcpy(&anch[(size_t)th * NQ * W], q.data(), 8 * (size_t)NQ * W); anchOp[th] = i + 1; }
          if (any) mark(o.q[0]);
        } break;
        default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
      }
    }
    if (inWin) test(K.nops);
    printf("thread %d: %" PRIu64 " tests, %" PRIu64 " points\n", tid, ntest, point);
  };
  std::vector<std::thread> thr; for (int t = 0; t < NT; t++) thr.emplace_back(worker, t);
  for (auto& t : thr) t.join();
  for (int j = 0; j < NTG; j++) if (!found[j]) fprintf(fo, "MISS %" PRIu64 "\n", tg[j]);
  fclose(fo);
  printf("done (%.0fs)\n", now() - t0);
  return 0;
}
