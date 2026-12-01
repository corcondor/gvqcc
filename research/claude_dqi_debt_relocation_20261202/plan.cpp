// plan (own tool, w_push34): for each measured flag wire, when was it last touched before its measurement, and which
// "zero for all weights <= k" groups of independent wires exist at that time and just before the measurement?
// usage: plan in.kmb batches.bin weights.bin  h1 q1  [h2 q2 ...]     (stratified lanes, weights 18..35)
#include "kmbm.h"
#include <algorithm>
#include <cinttypes>
#include <map>
#include <set>

static const int NCLS = 18, W = 64;

int main(int argc, char** argv) {
  if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq, NB = K.nb;
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  struct Tg { u64 h; u32 q; u64 last = 0; std::vector<u64> times; };
  std::vector<Tg> T;
  for (int a = 4; a + 1 < argc; a += 2) T.push_back({strtoull(argv[a], 0, 10), (u32)strtoul(argv[a + 1], 0, 10)});
  // pass 1: last operation touching the wire before its measurement, and stack-empty positions
  std::vector<std::vector<u64>> touches(T.size());
  { KDec d(K); KOp o; u64 depth = 0; u64 maxh = 0; for (auto& t : T) maxh = std::max(maxh, t.h);
    std::vector<u64> emptyPos;  // not stored in full: only near the interesting windows
    while (d.next(o)) {
      const u64 i = d.i - 1; if (i > maxh) break;
      for (size_t k = 0; k < T.size(); k++) if (i < T[k].h && o.base != OP_POP) { const int n = o.nq; for (int z = 0; z < n; z++) if (o.q[z] == T[k].q) { T[k].last = i; break; } }
    } }
  // pass 2: simulate; at chosen times print the groups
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
  u64 M[NCLS][W]; memset(M, 0, sizeof(M)); for (int s = 0; s < 64 * W; s++) M[wt[s] - 18][s >> 6] |= 1ULL << (s & 63);
  // snapshot times: just after the last touch, midway, just before the measurement
  std::vector<std::pair<u64, size_t>> snaps;
  for (size_t k = 0; k < T.size(); k++) { printf("target h=%" PRIu64 " wire q%u: last touched at op %" PRIu64 " (%" PRIu64 " ops before the measurement)\n", T[k].h, T[k].q, T[k].last, T[k].h - T[k].last);
    const u64 a = T[k].last + 1, b = T[k].h; snaps.push_back({a, k}); snaps.push_back({a + (b - a) / 3, k}); snaps.push_back({a + 2 * (b - a) / 3, k}); snaps.push_back({b, k}); }
  std::sort(snaps.begin(), snaps.end());
  size_t si = 0;
  std::vector<u64> top(W, ~0ULL), cm(W); std::vector<std::vector<u64>> stk;
  KDec d(K); KOp o;
  auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
  while (d.next(o) && si < snaps.size()) {
    const u64 i = d.i - 1;
    while (si < snaps.size() && stk.empty() && i >= snaps[si].first && !(o.base == OP_POP && !(o.op & 128))) {
      const size_t tk = snaps[si].second;
      // profiles
      std::vector<u32> zprof(NQ);
      for (u32 s = 0; s < NQ; s++) { u32 z = 0; for (int c = 0; c < NCLS; c++) { u64 any = 0; for (int k = 0; k < W; k++) any |= q[(size_t)s * W + k] & M[c][k]; if (!any) z |= 1u << c; } zprof[s] = z; }
      printf("  time op %" PRIu64 " (target %" PRIu64 ", %" PRId64 " before its measurement): groups [weight<=k zero]:", i, T[tk].h, (long long)(T[tk].h - i));
      for (int k = 0; k < NCLS; k++) {
        const u32 want = (2u << k) - 1;  // classes 0..k zero
        std::vector<u32> cand; for (u32 s = 0; s < NQ; s++) if (zprof[s] == want) cand.push_back(s);
        // rank over lanes of weights > k
        std::vector<std::vector<u64>> basis; int rank = 0; std::vector<u32> pick;
        u64 mask[W]; for (int w = 0; w < W; w++) { mask[w] = 0; for (int c = k + 1; c < NCLS; c++) mask[w] |= M[c][w]; }
        std::vector<i32> piv(64 * W, -1); std::vector<std::vector<u64>> bs;
        for (u32 s : cand) {
          std::vector<u64> x(W); for (int w = 0; w < W; w++) x[w] = q[(size_t)s * W + w] & mask[w];
          int w0 = 0; bool ok = true;
          for (;;) { while (w0 < W && !x[w0]) w0++; if (w0 == W) { ok = false; break; } const int p = 64 * w0 + __builtin_ctzll(x[w0]); if (piv[p] < 0) { piv[p] = (i32)bs.size(); bs.push_back(x); break; } const auto& y = bs[piv[p]]; for (int w = w0; w < W; w++) x[w] ^= y[w]; }
          if (ok) { pick.push_back(s); if (pick.size() == 24) break; }
        }
        if (!cand.empty()) printf(" k=%d:%zu(indep %zu)", k + 18, cand.size(), pick.size());
      }
      printf("\n"); fflush(stdout);
      si++;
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
