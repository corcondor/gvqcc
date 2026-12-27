// ztab (own tool, w_push34): at chosen times, which wires are identically zero for which error weights?  Wires that are
// zero for all weights up to k (a "high word" of the locator) make wide zero tests, which a random Toeplitz sketch can shrink.
// usage: ztab in.kmb batches.bin weights.bin snap_op [snap_op ...]      (stratified lanes, weights 18..35)
#include "kmbm.h"
#include <algorithm>
#include <cinttypes>
#include <map>

static const int NCLS = 18, W = 64;

int main(int argc, char** argv) {
  if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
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
  u64 M[NCLS][W]; memset(M, 0, sizeof(M));
  for (int s = 0; s < 64 * W; s++) M[wt[s] - 18][s >> 6] |= 1ULL << (s & 63);
  std::vector<u64> snaps; for (int a = 4; a < argc; a++) snaps.push_back(strtoull(argv[a], 0, 10));
  std::sort(snaps.begin(), snaps.end());
  size_t si = 0;
  std::vector<u64> top(W, ~0ULL), cm(W); std::vector<std::vector<u64>> stk;
  KDec d(K); KOp o;
  auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
  auto range = [&](u32 m) { std::string s; int a = -1; for (int c = 0; c <= NCLS; c++) { const bool on = c < NCLS && ((m >> c) & 1); if (on && a < 0) a = c; if (!on && a >= 0) { if (!s.empty()) s += ","; s += (a == c - 1) ? std::to_string(a + 18) : std::to_string(a + 18) + "-" + std::to_string(c - 1 + 18); a = -1; } } return s.empty() ? std::string("none") : s; };
  while (d.next(o) && si < snaps.size()) {
    const u64 i = d.i - 1;
    if (stk.empty() && i >= snaps[si] && !(o.base == OP_POP && !(o.op & 128))) {
      std::map<u32, int> prof; int allZero = 0, never = 0;
      std::map<u32, std::vector<u32>> who;
      for (u32 s = 0; s < NQ; s++) {
        u32 z = 0;
        for (int c = 0; c < NCLS; c++) { u64 any = 0; for (int k = 0; k < W; k++) any |= q[(size_t)s * W + k] & M[c][k]; if (!any) z |= 1u << c; }
        if (z == (1u << NCLS) - 1) allZero++; else if (z == 0) never++; else { prof[z]++; who[z].push_back(s); }
      }
      printf("snapshot at op %" PRIu64 " (requested %" PRIu64 "): %d wires zero for every weight, %d wires never identically zero, %zu partial profiles\n", i, snaps[si], allZero, never, prof.size());
      std::vector<std::pair<int, u32>> v; for (auto& kv : prof) v.push_back({kv.second, kv.first});
      std::sort(v.rbegin(), v.rend());
      for (size_t k = 0; k < v.size() && k < 14; k++) { printf("   %3d wires zero only for weights %s  (e.g.", v[k].first, range(v[k].second).c_str()); for (size_t t = 0; t < who[v[k].second].size() && t < 4; t++) printf(" q%u", who[v[k].second][t]); printf(")\n"); }
      fflush(stdout);
      si++;
      while (si < snaps.size() && snaps[si] <= i) si++;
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
      case OP_HMR: {
        for (int k = 0; k < W; k++) {
          u64 z = 0x9E3779B97F4A7C15ULL * (i + 1) + 0xD1B54A32D192ED03ULL * (u64)(k + 1);
          z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; z ^= z >> 31;
          a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (z & cm[k]);
        }
      } break;
      default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
    }
  }
  return 0;
}
