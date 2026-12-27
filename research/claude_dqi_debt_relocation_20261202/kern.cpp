// kern (own tool, w_push34): at chosen times, how many independent XOR combinations of the 900 wires vanish for all
// weights <= k?  (left kernel dimension d_k of the wires over the lanes of weight <= k).  d_k - d_{k+1} counts the
// combinations that vanish up to weight k but not at k+1: the size of a testable "weight <= k" group.
// usage: kern in.kmb batches.bin weights.bin snap_op [snap_op ...]      (stratified lanes, weights 18..35, 256 batches)
#include "kmbm.h"
#include <algorithm>
#include <cinttypes>

static const int NCLS = 18;

int main(int argc, char** argv) {
  if (argc < 5) return 1;
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq, NB = K.nb;
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  FILE* fi = fopen(argv[2], "rb"); u32 NBATCH = 0; if (!fi || fread(&NBATCH, 4, 1, fi) != 1) return 2;
  const int W = (int)NBATCH, LANES = 64 * W;
  std::vector<u64> q((size_t)NQ * W, 0), bits((size_t)(NB + 16) * W, 0);
  for (int b = 0; b < W; b++) {
    std::vector<u64> rec(sq.size() + eb.size() + 1);
    if (fread(rec.data(), 8, rec.size(), fi) != rec.size()) return 2;
    for (size_t k = 0; k < sq.size(); k++) q[(size_t)sq[k] * W + b] = rec[k];
    for (size_t k = 0; k < eb.size(); k++) bits[(size_t)eb[k] * W + b] = rec[sq.size() + k];
  }
  fclose(fi);
  std::vector<u8> wt(LANES); { FILE* f = fopen(argv[3], "rb"); if (!f || fread(wt.data(), 1, wt.size(), f) != wt.size()) return 2; fclose(f); }
  // lane masks for "weight <= k"
  std::vector<std::vector<u64>> LE(NCLS, std::vector<u64>(W, 0)); std::vector<int> nl(NCLS, 0);
  for (int s = 0; s < LANES; s++) for (int k = wt[s] - 18; k < NCLS; k++) { LE[k][s >> 6] |= 1ULL << (s & 63); nl[k]++; }
  std::vector<u64> snaps; for (int a = 4; a < argc; a++) snaps.push_back(strtoull(argv[a], 0, 10));
  std::sort(snaps.begin(), snaps.end()); size_t si = 0;
  std::vector<u64> top(W, ~0ULL), cm(W); std::vector<std::vector<u64>> stk;
  KDec d(K); KOp o;
  auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
  while (d.next(o) && si < snaps.size()) {
    const u64 i = d.i - 1;
    if (stk.empty() && i >= snaps[si] && !(o.base == OP_POP && !(o.op & 128))) {
      printf("op %" PRIu64 " (requested %" PRIu64 "): kernel dimension d_k of the 900 wires over lanes of weight <= k (lanes %d..):", i, snaps[si], nl[0]);
      std::vector<int> dk(NCLS);
      for (int k = 0; k < NCLS; k++) {
        // rank of the 900 wire vectors restricted to lanes of weight <= k
        std::vector<i32> piv(LANES, -1); std::vector<std::vector<u64>> bs; int rank = 0;
        for (u32 s = 0; s < NQ; s++) {
          std::vector<u64> x(W); u64 any = 0; for (int w = 0; w < W; w++) { x[w] = q[(size_t)s * W + w] & LE[k][w]; any |= x[w]; }
          if (!any) continue;
          int w0 = 0;
          for (;;) { while (w0 < W && !x[w0]) w0++; if (w0 == W) break; const int p = 64 * w0 + __builtin_ctzll(x[w0]); if (piv[p] < 0) { piv[p] = (i32)bs.size(); bs.push_back(x); rank++; break; } const auto& y = bs[piv[p]]; for (int w = w0; w < W; w++) x[w] ^= y[w]; }
        }
        dk[k] = (int)NQ - rank;
      }
      for (int k = 0; k < NCLS; k++) printf(" k%d:%d", k + 18, dk[k]);
      printf("\n   testable group size d_k-d_(k+1):"); for (int k = 0; k + 1 < NCLS; k++) printf(" k%d:%d", k + 18, dk[k] - dk[k + 1]);
      printf("\n"); fflush(stdout); si++; while (si < snaps.size() && snaps[si] <= i) si++;
    }
    if (o.base == OP_POP) {
      if (o.op & 128) { stk.push_back(top); const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= b[k] ^ inv; }
      else if (!stk.empty()) { top = stk.back(); stk.pop_back(); }
      continue;
    }
    if (o.hascond) { const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (b[k] ^ inv); }
    else cm = top;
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
      case OP_HMR: { for (int k = 0; k < W; k++) { u64 z = 0x9E3779B97F4A7C15ULL * (i + 1) + 0xD1B54A32D192ED03ULL * (u64)(k + 1); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; z ^= z >> 31; a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (z & cm[k]); } } break;
      default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
    }
  }
  return 0;
}
