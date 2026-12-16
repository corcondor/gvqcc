// reloc2 (own tool, w_push34): dense search for given measurements; also pairs (wires at the measurement time plus
// wires at a later time).  usage: reloc2 in.kmb batches.bin step nthreads out.txt hmr_op [hmr_op ...]
#include "kmbm.h"
#include <thread>
#include <mutex>
#include <chrono>
#include <cinttypes>
#include <algorithm>

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct Basis {
  int W, CW; std::vector<i32> piv; std::vector<u64> x, c;
  void init(int w, int cw) { W = w; CW = cw; piv.assign(64 * w, -1); x.clear(); c.clear(); }
  int reduce(u64* v, u64* cv) const {
    int w0 = 0;
    for (;;) {
      while (w0 < W && !v[w0]) w0++;
      if (w0 == W) return -1;
      const int p = 64 * w0 + __builtin_ctzll(v[w0]);
      const i32 r = piv[p];
      if (r < 0) return p;
      const u64* y = &x[(size_t)r * W]; for (int k = w0; k < W; k++) v[k] ^= y[k];
      const u64* z = &c[(size_t)r * CW]; for (int k = 0; k < CW; k++) cv[k] ^= z[k];
    }
  }
  void add(const u64* vin, int tag, std::vector<u64>& v, std::vector<u64>& cv) {
    memcpy(v.data(), vin, 8 * W); std::fill(cv.begin(), cv.end(), 0); cv[tag >> 6] |= 1ULL << (tag & 63);
    const int p = reduce(v.data(), cv.data());
    if (p >= 0) { piv[p] = (i32)(x.size() / W); x.insert(x.end(), v.begin(), v.end()); c.insert(c.end(), cv.begin(), cv.end()); }
  }
};

int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage\n"); return 1; }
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
  const u64 step = strtoull(argv[3], 0, 10); const int NT = atoi(argv[4]);
  std::vector<u64> tg; for (int a = 6; a < argc; a++) tg.push_back(strtoull(argv[a], 0, 10));
  std::sort(tg.begin(), tg.end());
  const int NTG = (int)tg.size();
  // wire tags: 0..NQ-1 current wires, NQ constant, NQ+1.. wires at the measurement time (pair mode)
  const int CW1 = (NQ + 1 + 63) / 64, CW2 = (2 * NQ + 1 + 63) / 64;
  struct Hit { bool found = false; bool pair = false; u64 t = 0; std::vector<u32> sup, sup0; int cst = 0; };
  std::vector<Hit> best(NTG); std::mutex mu;
  auto record = [&](int j, u64 t, const u64* cv, bool pair) {
    Hit h; h.found = true; h.pair = pair; h.t = t; h.cst = (cv[NQ >> 6] >> (NQ & 63)) & 1;
    for (u32 s = 0; s < NQ; s++) if ((cv[s >> 6] >> (s & 63)) & 1) h.sup.push_back(s);
    if (pair) for (u32 s = 0; s < NQ; s++) { const u32 g = NQ + 1 + s; if ((cv[g >> 6] >> (g & 63)) & 1) h.sup0.push_back(s); }
    std::lock_guard<std::mutex> lk(mu);
    Hit& b = best[j];
    if (!b.found || h.sup.size() + h.sup0.size() < b.sup.size() + b.sup0.size()) {
      b = h;
      printf("HIT hmr_op %" PRIu64 " at %" PRIu64 " pair %d const %d nsup %zu+%zu (%.0fs)\n", tg[j], t, pair, h.cst, h.sup.size(), h.sup0.size(), now() - t0);
      fflush(stdout);
    }
  };
  auto worker = [&](int tid) {
    std::vector<u64> q((size_t)NQ * W, 0), bits((size_t)(NB + 16) * W, 0), ones(W, ~0ULL);
    for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &synIn[k * W], 8 * W);
    for (size_t k = 0; k < eb.size(); k++) memcpy(&bits[(size_t)eb[k] * W], &mIn[k * W], 8 * W);
    std::vector<u64> top(W, ~0ULL), cm(W), val((size_t)NTG * W, 0);
    std::vector<std::vector<u64>> stk;
    std::vector<u8> have(NTG, 0), done(NTG, 0), donep(NTG, 0), qm(NTG, 0);
    std::vector<Basis> pre(NTG);  // wires at the measurement time, without the measured wire
    Basis B; std::vector<u64> v(W), cv(CW1), v2(W), cv2(CW2), x(W);
    u64 next = tg[0] + 1 + (u64)tid * step; const u64 stride = (u64)NT * step; u64 nsnap = 0;
    KDec d(K); KOp o; int th = 0;
    auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
    while (d.next(o)) {
      const u64 i = d.i - 1;
      if (i >= next && stk.empty()) {
        bool any = false; for (int j = 0; j < NTG; j++) if (have[j] && !done[j]) any = true;
        if (any) {
          B.init(W, CW1);
          for (u32 s = 0; s < NQ; s++) B.add(&q[(size_t)s * W], (int)s, v, cv);
          B.add(ones.data(), (int)NQ, v, cv);
          for (int j = 0; j < NTG; j++) if (have[j] && !done[j]) {
            memcpy(v.data(), &val[(size_t)j * W], 8 * W); std::fill(cv.begin(), cv.end(), 0);
            if (B.reduce(v.data(), cv.data()) < 0) { record(j, i, cv.data(), false); done[j] = 1; }
          }
        }
        if (nsnap % 40 == (u64)(tid * 10) % 40) {  // pair mode on a coarser grid
          for (int j = 0; j < NTG; j++) if (have[j] && !done[j] && !donep[j]) {
            Basis P = pre[j];
            for (u32 s = 0; s < NQ; s++) P.add(&q[(size_t)s * W], (int)s, v2, cv2);
            memcpy(v2.data(), &val[(size_t)j * W], 8 * W); std::fill(cv2.begin(), cv2.end(), 0);
            if (P.reduce(v2.data(), cv2.data()) < 0) { record(j, i, cv2.data(), true); donep[j] = 1; }
          }
        }
        nsnap++;
        next += stride;
      }
      if (o.base == OP_POP) {
        if (o.op & 128) { stk.push_back(top); const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= b[k] ^ inv; }
        else if (!stk.empty()) { top = stk.back(); stk.pop_back(); }
        continue;
      }
      if (o.hascond) { const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (b[k] ^ inv); }
      else cm = top;
      u64* a = o.nq >= 1 ? &q[(size_t)o.q[0] * W] : nullptr;
      u64* c1 = o.nq >= 2 ? &q[(size_t)o.q[1] * W] : nullptr;
      u64* c2 = o.nq >= 3 ? &q[(size_t)o.q[2] * W] : nullptr;
      switch (o.base) {
        case OP_CCX: for (int k = 0; k < W; k++) c2[k] ^= a[k] & c1[k] & cm[k]; break;
        case OP_CCZ: case OP_CZ: case OP_Z: case OP_NEG: break;
        case OP_CSWAP: for (int k = 0; k < W; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= y; c2[k] ^= y; } break;
        case OP_CX: for (int k = 0; k < W; k++) c1[k] ^= a[k] & cm[k]; break;
        case OP_SWAP: for (int k = 0; k < W; k++) { const u64 y = (a[k] ^ c1[k]) & cm[k]; a[k] ^= y; c1[k] ^= y; } break;
        case OP_X: for (int k = 0; k < W; k++) a[k] ^= cm[k]; break;
        case OP_R: for (int k = 0; k < W; k++) a[k] &= ~cm[k]; break;
        case OP_BS0: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] &= ~cm[k]; } break;
        case OP_BS1: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] |= cm[k]; } break;
        case OP_BINV: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] ^= cm[k]; } break;
        case OP_HMR: {
          while (th < NTG && tg[th] < i) th++;
          if (th < NTG && tg[th] == i) {
            memcpy(&val[(size_t)th * W], a, 8 * W); have[th] = 1;
            pre[th].init(W, CW2);
            for (u32 s = 0; s < NQ; s++) if (s != o.q[0]) pre[th].add(&q[(size_t)s * W], (int)(NQ + 1 + s), v2, cv2);
            pre[th].add(ones.data(), (int)NQ, v2, cv2);
          }
          u64* b = bp(o.bit); for (int k = 0; k < W; k++) { a[k] &= ~cm[k]; b[k] &= ~cm[k]; }
        } break;
        default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
      }
    }
  };
  std::vector<std::thread> thr; for (int t = 0; t < NT; t++) thr.emplace_back(worker, t);
  for (auto& t : thr) t.join();
  FILE* fo = fopen(argv[5], "w");
  for (int j = 0; j < NTG; j++) {
    const Hit& h = best[j];
    if (!h.found) { fprintf(fo, "MISS %" PRIu64 "\n", tg[j]); continue; }
    fprintf(fo, "HIT %" PRIu64 " at %" PRIu64 " pair %d const %d cur %zu", tg[j], h.t, h.pair, h.cst, h.sup.size());
    for (u32 s : h.sup) fprintf(fo, " %u", s);
    fprintf(fo, " atmeas %zu", h.sup0.size());
    for (u32 s : h.sup0) fprintf(fo, " %u", s);
    fprintf(fo, "\n");
  }
  fclose(fo);
  printf("done %.0fs\n", now() - t0);
  return 0;
}
