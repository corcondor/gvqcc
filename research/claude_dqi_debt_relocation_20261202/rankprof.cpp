// rankprof / peak profile (own tool, w_push34): how many of the 900 wires hold a nonzero value at each moment on
// 4096 valid lanes (official error weights), where the peaks are, and how many wires are linearly redundant there
// (XOR of other wire values and constants).  A wire that is zero or redundant at every moment could be removed by
// relabelling or by a CNOT round trip.  "zero on 4096 lanes" is evidence, not a proof.
// usage: rankprof circuit.kmb antilog weights lo hi step out.tsv      (lo..hi: window listed in out.tsv)
#include "kmbm.h"
#include <algorithm>
#include <cinttypes>

static const int W = 64, LANES = 64 * W;
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };

int main(int argc, char** argv) {
  if (argc < 8) { fprintf(stderr, "usage\n"); return 1; }
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq;
  const u64 lo = strtoull(argv[4], 0, 10), hi = strtoull(argv[5], 0, 10), step = strtoull(argv[6], 0, 10);
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[3], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  std::vector<u8> isS(NQ, 0); for (u32 s : sq) isS[s] = 1;
  std::vector<u64> q((size_t)NQ * W, 0), b((size_t)(K.nb + 16) * W, 0), syn(sq.size() * (size_t)W), mk(eb.size() * (size_t)W);
  { Rng g{mix(0x5EED2027ULL)};
    for (auto& v : mk) v = g.next();
    std::vector<u32> pos; std::vector<u8> used(4095, 0);
    for (int s = 0; s < LANES; s++) {
      int k; { const double u = (g.next() >> 11) * (1.0 / 9007199254740992.0); k = 0; while (k + 1 < (int)cdf.size() && u > cdf[k]) k++; }
      const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
      pos.clear();
      while ((int)pos.size() < k) { const u32 p = g.below(4095); if (!used[p]) { used[p] = 1; pos.push_back(p); } }
      u32 S[70] = {0};
      for (u32 p : pos) { used[p] = 0; const u32 v = 1 + g.below(4095); u32 e = (lg[v] + p) % 4095; for (int i = 0; i < 70; i++) { S[i] ^= alog[e]; e += p; if (e >= 4095) e -= 4095; } }
      for (int i = 0; i < 70; i++) for (int bb = 0; bb < 12; bb++) if ((S[i] >> bb) & 1) syn[(size_t)(i * 12 + bb) * W + w] |= bit;
    } }
  for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
  for (size_t k = 0; k < eb.size(); k++) memcpy(&b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
  u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
  std::vector<std::vector<u64>> stk; int depth = 0;
  KDec d(K); KOp o;
  auto bp = [&](u32 bb) { return &b[(size_t)bb * W]; };
  std::vector<u8> nz(NQ, 0); int live = 0, liveWork = 0;
  auto refresh = [&](u32 w) { u64 any = 0; const u64* c = &q[(size_t)w * W]; for (int k = 0; k < W; k++) any |= c[k];
    const u8 v = any != 0; if (v != nz[w]) { const int dlt = v ? 1 : -1; live += dlt; if (!isS[w]) liveWork += dlt; nz[w] = v; } };
  for (u32 w = 0; w < NQ; w++) refresh(w);
  std::vector<u64> bv((size_t)(NQ + 1) * W); std::vector<int> pb(NQ + 1);
  auto redundancy = [&](std::vector<u32>& deps) -> int {
    int n = 0;
    auto insert = [&](const u64* col) -> bool {
      u64 tv[W]; memcpy(tv, col, 8 * W);
      for (int j = 0; j < n; j++) if ((tv[pb[j] >> 6] >> (pb[j] & 63)) & 1) for (int k = 0; k < W; k++) tv[k] ^= bv[(size_t)j * W + k];
      for (int k = 0; k < W; k++) if (tv[k]) { pb[n] = k * 64 + __builtin_ctzll(tv[k]); memcpy(&bv[(size_t)n * W], tv, 8 * W); n++; return true; }
      return false; };
    u64 one[W]; for (int k = 0; k < W; k++) one[k] = ~0ULL; insert(one);
    for (int pass = 0; pass < 2; pass++)
      for (u32 w = 0; w < NQ; w++) { if ((pass == 0) != (isS[w] != 0) || !nz[w]) continue; if (!insert(&q[(size_t)w * W])) deps.push_back(w); }
    return (int)deps.size(); };
  FILE* out = fopen(argv[7], "w");
  // histograms over op positions (state after the op) and segments at the highest levels
  std::vector<u64> hist(NQ + 1, 0); int maxLive = live; u64 firstAtMax = 0;
  struct Seg { u64 start, end; int level; int red; u32 alloc; u32 kind; };
  std::vector<Seg> segs; bool inSeg = false; u64 nRedChecks = 0, segCount = 0; int segLevel = 0;
  std::vector<u64> redHist(64, 0);
  u64 nextS = lo; int hz[64] = {0}, hd[64] = {0}; u64 nsamp = 0;
  const int TOP = (int)NQ - 2;      // segments with live >= 898 are listed
  u32 lastAlloc = 0xffffffffu;
  while (d.next(o)) {
    const u64 i = d.i - 1;
    if (o.base == OP_POP) {
      if (o.op & 128) { depth++; stk.emplace_back(top, top + W); const u64* bb = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= bb[k] ^ inv; }
      else if (!stk.empty()) { depth--; memcpy(top, stk.back().data(), 8 * W); stk.pop_back(); }
      hist[live]++;
      continue;
    }
    if (o.hascond) { const u64* bb = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (bb[k] ^ inv); }
    else memcpy(cm, top, 8 * W);
    u64* a = o.nq >= 1 ? &q[(size_t)o.q[0] * W] : nullptr;
    u64* c1 = o.nq >= 2 ? &q[(size_t)o.q[1] * W] : nullptr;
    u64* c2 = o.nq >= 3 ? &q[(size_t)o.q[2] * W] : nullptr;
    const int before = live;
    switch (o.base) {
      case OP_CCX: for (int k = 0; k < W; k++) c2[k] ^= a[k] & c1[k] & cm[k]; refresh(o.q[2]); if (live > before) lastAlloc = o.q[2]; break;
      case OP_CCZ: case OP_CZ: case OP_Z: case OP_NEG: break;
      case OP_CSWAP: for (int k = 0; k < W; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= y; c2[k] ^= y; } refresh(o.q[1]); refresh(o.q[2]); break;
      case OP_CX: for (int k = 0; k < W; k++) c1[k] ^= a[k] & cm[k]; refresh(o.q[1]); if (live > before) lastAlloc = o.q[1]; break;
      case OP_SWAP: for (int k = 0; k < W; k++) { const u64 y = (a[k] ^ c1[k]) & cm[k]; a[k] ^= y; c1[k] ^= y; } refresh(o.q[0]); refresh(o.q[1]); break;
      case OP_X: for (int k = 0; k < W; k++) a[k] ^= cm[k]; refresh(o.q[0]); if (live > before) lastAlloc = o.q[0]; break;
      case OP_R: for (int k = 0; k < W; k++) a[k] &= ~cm[k]; refresh(o.q[0]); break;
      case OP_BS0: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] &= ~cm[k]; } break;
      case OP_BS1: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] |= cm[k]; } break;
      case OP_BINV: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] ^= cm[k]; } break;
      case OP_HMR: {
        const u64 base = mix(0xC0FFEE) + i * 0xD1B54A32D192ED03ULL; u64* bb = bp(o.bit);
        for (int k = 0; k < W; k++) { const u64 r = mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (r & cm[k]); }
        refresh(o.q[0]);
      } break;
      default: fprintf(stderr, "unknown op %u\n", o.base); return 3;
    }
    hist[live]++;
    if (live > maxLive) { maxLive = live; firstAtMax = i; }
    if (live >= TOP) {
      if (!inSeg || live != segLevel) {
        if (inSeg) segs.back().end = i;
        segCount++;
        Seg s{i, i, live, -1, lastAlloc, (u32)o.base};
        if (live == (int)NQ && (nRedChecks < 3000 || segCount % 97 == 0)) { std::vector<u32> deps; s.red = redundancy(deps); nRedChecks++; redHist[std::min(s.red, 63)]++; }
        if (segs.size() < 400000) segs.push_back(s); else segs.back() = s;
        inSeg = true; segLevel = live;
      }
    } else if (inSeg) { segs.back().end = i; inSeg = false; }
    if (i >= nextS && i <= hi && depth == 0) {
      nextS = i + step;
      std::vector<u32> deps; const int r = redundancy(deps);
      const int zero = (int)NQ - live;
      hz[std::min(zero, 63)]++; hd[std::min(r, 63)]++; nsamp++;
      fprintf(out, "%" PRIu64 " zero %d liveWork %d dep %d", i, zero, liveWork, r);
      for (size_t k = 0; k < deps.size() && k < 12; k++) fprintf(out, " %u%s", deps[k], isS[deps[k]] ? "s" : "");
      fprintf(out, "\n");
    }
  }
  fclose(out);
  printf("wires %u (syndrome %zu), max nonzero at once %d, first at op %" PRIu64 "\n", NQ, sq.size(), maxLive, firstAtMax);
  { u64 tot = 0; for (u64 h : hist) tot += h; printf("op positions by number of nonzero wires (top 12 levels):");
    for (int v = maxLive; v >= 0 && v > maxLive - 12; v--) printf(" %d:%" PRIu64 "(%.2f%%)", v, hist[v], 100.0 * hist[v] / tot); printf("\n"); }
  { u64 n[3] = {0}, len[3] = {0}; for (const Seg& s : segs) { const int k = (int)NQ - s.level; if (k >= 0 && k < 3) { n[k]++; len[k] += s.end - s.start; } }
    for (int k = 0; k < 3; k++) printf("segments with %u nonzero: %" PRIu64 ", total length %" PRIu64 " ops\n", NQ - k, n[k], len[k]); }
  printf("redundant wires at the start of full segments (checked %" PRIu64 "):", nRedChecks); for (int k = 0; k < 64; k++) if (redHist[k]) printf(" %d:%" PRIu64, k, redHist[k]); printf("\n");
  printf("samples %" PRIu64 " in [%" PRIu64 ", %" PRIu64 "]\n", nsamp, lo, hi);
  printf("histogram of zero wires:     "); for (int k = 0; k < 64; k++) if (hz[k]) printf(" %d:%d", k, hz[k]); printf("\n");
  printf("histogram of redundant wires:"); for (int k = 0; k < 64; k++) if (hd[k]) printf(" %d:%d", k, hd[k]); printf("\n");
  { FILE* f = fopen("peaks.tsv", "w");
    for (const Seg& s : segs) if (s.level == maxLive) fprintf(f, "%" PRIu64 " %" PRIu64 " level %d red %d alloc %u%s by %u\n", s.start, s.end, s.level, s.red, s.alloc, s.alloc < NQ && isS[s.alloc] ? "s" : "", s.kind);
    fclose(f); }
  return 0;
}
