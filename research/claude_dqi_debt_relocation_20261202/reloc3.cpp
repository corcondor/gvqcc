// reloc3 (own tool, w_push34): quadratic relocation search.  The measured value may be const XOR wires XOR products of
// pairs of workspace (non-syndrome) wires at one later point; products cost nothing (CZ).  usage:
// reloc3 in.kmb batches.bin step nthreads out.txt seconds hmr_op [hmr_op ...]
#include "kmbm.h"
#include <thread>
#include <mutex>
#include <chrono>
#include <cinttypes>
#include <algorithm>

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

int main(int argc, char** argv) {
  if (argc < 8) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq, NB = K.nb;
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  std::vector<u8> isS(NQ, 0); for (u32 s : sq) isS[s] = 1;
  std::vector<u32> ws; for (u32 s = 0; s < NQ; s++) if (!isS[s]) ws.push_back(s);
  std::vector<std::pair<u32, u32>> pr; for (size_t a = 0; a < ws.size(); a++) for (size_t b = a + 1; b < ws.size(); b++) pr.push_back({ws[a], ws[b]});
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
  const u64 step = strtoull(argv[3], 0, 10); const int NT = atoi(argv[4]); const double budget = atof(argv[6]);
  std::vector<u64> tg; for (int a = 7; a < argc; a++) tg.push_back(strtoull(argv[a], 0, 10));
  std::sort(tg.begin(), tg.end());
  const int NTG = (int)tg.size();
  const u32 NC = NQ + 1 + (u32)pr.size(); const int CW = (NC + 63) / 64;
  printf("workspace %zu, products %zu, columns %u, lanes %d\n", ws.size(), pr.size(), NC, 64 * W); fflush(stdout);
  if ((u32)(64 * W) <= NC + 64) { printf("not enough lanes\n"); return 2; }
  std::vector<u8> found(NTG, 0); std::mutex mu;
  FILE* fo = fopen(argv[5], "w");
  auto worker = [&](int tid) {
    std::vector<u64> q((size_t)NQ * W, 0), bits((size_t)(NB + 16) * W, 0);
    for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &synIn[k * W], 8 * W);
    for (size_t k = 0; k < eb.size(); k++) memcpy(&bits[(size_t)eb[k] * W], &mIn[k * W], 8 * W);
    std::vector<u64> top(W, ~0ULL), cm(W), val((size_t)NTG * W, 0), v(W), cv(CW), prod(W);
    std::vector<std::vector<u64>> stk; std::vector<u8> have(NTG, 0);
    std::vector<i32> piv(64 * W); std::vector<u64> bx, bc; bx.reserve((size_t)NC * W); bc.reserve((size_t)NC * CW);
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
    std::vector<u64> ones(W, ~0ULL);
    u64 next = tg[0] + 1 + (u64)tid * step; const u64 stride = (u64)NT * step; u64 nsnap = 0;
    KDec d(K); KOp o; int th = 0;
    auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
    while (d.next(o)) {
      const u64 i = d.i - 1;
      if (now() - t0 > budget) break;
      if (i >= next && stk.empty()) {
        bool any = false; { std::lock_guard<std::mutex> lk(mu); for (int j = 0; j < NTG; j++) if (have[j] && !found[j]) any = true; }
        if (any) {
          std::fill(piv.begin(), piv.end(), -1); bx.clear(); bc.clear();
          for (u32 s = 0; s < NQ; s++) add(&q[(size_t)s * W], s);
          add(ones.data(), NQ);
          for (size_t k = 0; k < pr.size(); k++) { const u64* a = &q[(size_t)pr[k].first * W]; const u64* b2 = &q[(size_t)pr[k].second * W]; for (int w = 0; w < W; w++) prod[w] = a[w] & b2[w]; add(prod.data(), NQ + 1 + (u32)k); }
          for (int j = 0; j < NTG; j++) if (have[j]) {
            { std::lock_guard<std::mutex> lk(mu); if (found[j]) continue; }
            std::vector<u64> x(&val[(size_t)j * W], &val[(size_t)j * W] + W), c(CW, 0);
            if (reduce(x.data(), c.data()) < 0) {
              std::lock_guard<std::mutex> lk(mu);
              if (found[j]) continue;
              found[j] = 1;
              std::string s = "HIT " + std::to_string(tg[j]) + " at " + std::to_string(i) + " const " + std::to_string((c[NQ >> 6] >> (NQ & 63)) & 1) + " lin";
              int nl = 0, np = 0;
              for (u32 t = 0; t < NQ; t++) if ((c[t >> 6] >> (t & 63)) & 1) { s += " " + std::to_string(t); nl++; }
              s += " quad";
              for (size_t k = 0; k < pr.size(); k++) { const u32 t = NQ + 1 + (u32)k; if ((c[t >> 6] >> (t & 63)) & 1) { s += " " + std::to_string(pr[k].first) + "*" + std::to_string(pr[k].second); np++; } }
              fprintf(fo, "%s\n", s.c_str()); fflush(fo);
              printf("HIT %" PRIu64 " at %" PRIu64 " linear %d products %d (%.0fs)\n", tg[j], i, nl, np, now() - t0); fflush(stdout);
            }
          }
          nsnap++;
          if (tid == 0 && nsnap % 200 == 0) fprintf(stderr, "op %" PRIu64 " snapshots %" PRIu64 " (%.0fs)\n", i, nsnap, now() - t0);
        }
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
          if (th < NTG && tg[th] == i) { memcpy(&val[(size_t)th * W], a, 8 * W); have[th] = 1; }
          u64* b = bp(o.bit); for (int k = 0; k < W; k++) { a[k] &= ~cm[k]; b[k] &= ~cm[k]; }
        } break;
        default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
      }
    }
  };
  std::vector<std::thread> thr; for (int t = 0; t < NT; t++) thr.emplace_back(worker, t);
  for (auto& t : thr) t.join();
  for (int j = 0; j < NTG; j++) if (!found[j]) fprintf(fo, "MISS %" PRIu64 "\n", tg[j]);
  fclose(fo);
  printf("done %.0fs\n", now() - t0);
  return 0;
}
