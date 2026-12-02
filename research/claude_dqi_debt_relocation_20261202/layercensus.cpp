// relcensus (own tool, w_push34): linear relations among the PRODUCT BITS of the Toffoli-like gates of the DQI circuit.
// The circuit is simulated bit-parallel on stress inputs (error weights uniform 18..35); every gate's product bit
// (control AND control [AND control], masked by its classical condition) is recorded for all lanes.  For windows of
// consecutive gates the left kernel of the (gates x lanes) GF(2) matrix is computed: a kernel vector is a relation
// "XOR of these products == 0" that holds on every sampled lane (so a candidate exact relation).
// LAYER-ALIGNED variant (layercensus): the analysis windows are the layers of layers_konrad.tsv (ordinal ranges), keep = all relations.
// usage: layercensus in.kmb antilog.txt weights.txt passes nthreads layers.tsv minN outdir seed
#include "kmbm.h"
#include <thread>
#include <atomic>
#include <mutex>
#include <chrono>
#include <cinttypes>
#include <algorithm>
#include <unordered_map>
#include <string>

static const int W = 64, LANES = 64 * W;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };

static void simulate(const Kmb& K, std::vector<u64>& q, std::vector<u64>& bits, std::vector<u64>& ph, u64 seed, u64 pass,
                     u64* prodOut, size_t stride, size_t off) {
  u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
  std::vector<std::vector<u64>> stk;
  KDec d(K); KOp o; size_t ord = 0;
  auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
  while (d.next(o)) {
    const u64 i = d.i - 1;
    if (o.base == OP_POP) {
      if (o.op & 128) { stk.emplace_back(top, top + W); const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= b[k] ^ inv; }
      else if (!stk.empty()) { memcpy(top, stk.back().data(), 8 * W); stk.pop_back(); }
      continue;
    }
    if (o.hascond) { const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (b[k] ^ inv); }
    else memcpy(cm, top, 8 * W);
    u64* a = o.nq >= 1 ? &q[(size_t)o.q[0] * W] : nullptr;
    u64* c1 = o.nq >= 2 ? &q[(size_t)o.q[1] * W] : nullptr;
    u64* c2 = o.nq >= 3 ? &q[(size_t)o.q[2] * W] : nullptr;
    switch (o.base) {
      case OP_CCX: { u64* po = prodOut + ord * stride + off; for (int k = 0; k < W; k++) { const u64 pr = a[k] & c1[k] & cm[k]; po[k] = pr; c2[k] ^= pr; } ord++; } break;
      case OP_CCZ: { u64* po = prodOut + ord * stride + off; for (int k = 0; k < W; k++) { const u64 pr = a[k] & c1[k] & c2[k] & cm[k]; po[k] = pr; ph[k] ^= pr; } ord++; } break;
      case OP_CSWAP: { u64* po = prodOut + ord * stride + off; for (int k = 0; k < W; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; po[k] = y; c1[k] ^= y; c2[k] ^= y; } ord++; } break;
      case OP_CX: for (int k = 0; k < W; k++) c1[k] ^= a[k] & cm[k]; break;
      case OP_CZ: for (int k = 0; k < W; k++) ph[k] ^= a[k] & c1[k] & cm[k]; break;
      case OP_SWAP: for (int k = 0; k < W; k++) { const u64 y = (a[k] ^ c1[k]) & cm[k]; a[k] ^= y; c1[k] ^= y; } break;
      case OP_Z: for (int k = 0; k < W; k++) ph[k] ^= a[k] & cm[k]; break;
      case OP_X: for (int k = 0; k < W; k++) a[k] ^= cm[k]; break;
      case OP_R: for (int k = 0; k < W; k++) a[k] &= ~cm[k]; break;
      case OP_NEG: for (int k = 0; k < W; k++) ph[k] ^= cm[k]; break;
      case OP_BS0: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] &= ~cm[k]; } break;
      case OP_BS1: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] |= cm[k]; } break;
      case OP_BINV: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] ^= cm[k]; } break;
      case OP_HMR: {
        const u64 base = mix(seed ^ (pass * 0x2545F4914F6CDD1DULL)) + i * 0xD1B54A32D192ED03ULL;
        u64* b = bp(o.bit);
        for (int k = 0; k < W; k++) { const u64 r = mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); ph[k] ^= a[k] & r & cm[k]; a[k] &= ~cm[k]; b[k] = (b[k] & ~cm[k]) | (r & cm[k]); }
      } break;
      default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
    }
  }
}

struct WinRes { size_t start = 0, end = 0; int nrows = 0, rank = 0, nrel = 0, nzero = 0, ndup = 0; std::vector<std::vector<u32>> rels; };

static WinRes analyze(size_t s, size_t e, const u64* prod, size_t stride, int keep) {
  WinRes R; R.start = s; R.end = e;
  std::vector<u32> idx; idx.reserve(e - s);
  std::unordered_map<u64, u32> seen;
  for (size_t g = s; g < e; g++) {
    const u64* r = prod + g * stride; bool nz = false; u64 h = 1469598103934665603ULL;
    for (size_t w = 0; w < stride; w++) { if (r[w]) nz = true; h = (h ^ r[w]) * 1099511628211ULL; }
    if (!nz) { R.nzero++; continue; }
    auto it = seen.find(h);
    if (it != seen.end() && memcmp(prod + (size_t)it->second * stride, r, 8 * stride) == 0) { R.ndup++; continue; }
    seen[h] = (u32)g; idx.push_back((u32)g);
  }
  const int n = (int)idx.size(); R.nrows = n; const int cw = (n + 63) / 64;
  std::vector<u64> basis((size_t)n * stride), combo((size_t)n * cw);
  std::vector<int> pivOf(stride * 64, -1); std::vector<u64> r(stride), c(cw);
  int rank = 0;
  for (int i = 0; i < n; i++) {
    memcpy(r.data(), prod + (size_t)idx[i] * stride, 8 * stride); std::fill(c.begin(), c.end(), 0); c[i >> 6] |= 1ULL << (i & 63);
    size_t w = 0;
    for (;;) {
      while (w < stride && r[w] == 0) w++;
      if (w == stride) {
        R.nrel++;
        if ((int)R.rels.size() < keep) { std::vector<u32> gl; for (int j = 0; j < n; j++) if ((c[j >> 6] >> (j & 63)) & 1) gl.push_back(idx[j]); R.rels.push_back(gl); }
        break;
      }
      const int pc = (int)(w * 64 + __builtin_ctzll(r[w]));
      const int bi = pivOf[pc];
      if (bi < 0) { pivOf[pc] = rank; memcpy(&basis[(size_t)rank * stride], r.data(), 8 * stride); memcpy(&combo[(size_t)rank * cw], c.data(), 8 * cw); rank++; break; }
      const u64* b = &basis[(size_t)bi * stride]; for (size_t x = w; x < stride; x++) r[x] ^= b[x];
      const u64* cb = &combo[(size_t)bi * cw]; for (int x = 0; x < cw; x++) c[x] ^= cb[x];
    }
  }
  R.rank = rank;
  return R;
}

int main(int argc, char** argv) {
  if (argc < 10) { fprintf(stderr, "usage: relcensus in.kmb antilog weights passes nthreads window step outdir seed\n"); return 1; }
  const double t0 = now();
  Kmb P; P.load(argv[1]);
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  const int NP = atoi(argv[4]); const int NT = atoi(argv[5]); const std::string layersPath = argv[6]; const size_t MINN = strtoull(argv[7], 0, 10); const size_t WIN = 0, STEP = 0;
  const std::string outdir = argv[8]; const u64 seed0 = strtoull(argv[9], 0, 10);
  std::vector<u32> sq, eb;
  for (int i = 0; P.regs.count("S" + std::to_string(i)); i++) for (u32 id : P.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; P.regs.count("E" + std::to_string(j)); j++) for (u32 id : P.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  std::vector<u64> opIdx; std::vector<u8> kind;
  { KDec d(P); KOp o; while (d.next(o)) if (o.base == OP_CCX || o.base == OP_CCZ || o.base == OP_CSWAP) { opIdx.push_back(d.i - 1); kind.push_back(o.base == OP_CCX ? 0 : o.base == OP_CCZ ? 1 : 2); } }
  const size_t NG = opIdx.size(); const size_t stride = (size_t)NP * W;
  printf("[%.0fs] gates %zu, lanes %d (%d passes), stride %zu words, prod matrix %.2f GB\n", now() - t0, NG, NP * LANES, NP, stride, (double)NG * stride * 8 / 1e9); fflush(stdout);
  std::vector<u64> prod((size_t)NG * stride, 0);
  std::atomic<int> nextPass{0};
  auto worker = [&]() {
    std::vector<u64> q, b, ph(W), syn((size_t)sq.size() * W), mk((size_t)eb.size() * W);
    for (;;) {
      const int pass = nextPass++; if (pass >= NP) break;
      Rng g{mix(seed0 * 0x9E3779B97F4A7C15ULL + (u64)pass * 0x100000001B3ULL + 99)};
      for (auto& v : mk) v = g.next();
      std::fill(syn.begin(), syn.end(), 0);
      std::vector<u32> pos; std::vector<u8> used(4095, 0);
      for (int s = 0; s < LANES; s++) {
        const int k = 18 + (int)g.below(18);
        const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
        pos.clear();
        while ((int)pos.size() < k) { const u32 p = g.below(4095); if (!used[p]) { used[p] = 1; pos.push_back(p); } }
        u32 S[70] = {0};
        for (u32 p : pos) { used[p] = 0; const u32 v = 1 + g.below(4095); u32 e = (lg[v] + p) % 4095; for (int i = 0; i < 70; i++) { S[i] ^= alog[e]; e += p; if (e >= 4095) e -= 4095; } }
        for (int i = 0; i < 70; i++) for (int bb = 0; bb < 12; bb++) if ((S[i] >> bb) & 1) syn[(size_t)(i * 12 + bb) * W + w] |= bit;
      }
      q.assign((size_t)P.nq * W, 0); b.assign((size_t)(P.nb + 16) * W, 0); std::fill(ph.begin(), ph.end(), 0);
      for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
      for (size_t k = 0; k < eb.size(); k++) memcpy(&b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
      simulate(P, q, b, ph, 0xC0FFEE, (u64)pass, prod.data(), stride, (size_t)pass * W);
      printf("[%.0fs] pass %d done\n", now() - t0, pass); fflush(stdout);
    }
  };
  { std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(worker); for (auto& t : th) t.join(); }
  printf("[%.0fs] simulation done\n", now() - t0); fflush(stdout);

  // layer ranges from the layers tsv (column 4 = n gates of the layer; ordinals are consecutive)
  std::vector<std::pair<size_t, size_t>> ranges; std::vector<int> layerId;
  { FILE* f = fopen(layersPath.c_str(), "r"); char line[4096]; size_t cum = 0; int lid = 0;
    while (fgets(line, sizeof line, f)) { if (line[0] == '#') continue; unsigned long long a1, a2, a3, a4; if (sscanf(line, "%llu %llu %llu %llu", &a1, &a2, &a3, &a4) < 4) continue;
      const size_t n = (size_t)a4; if (n >= MINN && cum + n <= NG) { ranges.push_back({cum, cum + n}); layerId.push_back(lid); } cum += n; lid++; }
    fclose(f); printf("layers with >= %zu gates: %zu (total gates %zu)\n", MINN, ranges.size(), NG); }
  std::vector<WinRes> res(ranges.size()); std::atomic<size_t> nextW{0}; std::mutex mu; size_t done = 0;
  auto wworker = [&]() {
    for (;;) {
      const size_t k = nextW++; if (k >= ranges.size()) break;
      WinRes r = analyze(ranges[k].first, ranges[k].second, prod.data(), stride, 100000);
      std::lock_guard<std::mutex> lk(mu); res[k] = std::move(r); done++;
      if (done % 2000 == 0) { printf("[%.0fs] layers %zu/%zu\n", now() - t0, done, ranges.size()); fflush(stdout); }
    }
  };
  { std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(wworker); for (auto& t : th) t.join(); }
  FILE* fw = fopen((outdir + "/layer_rel.tsv").c_str(), "w"); FILE* fr = fopen((outdir + "/layer_rel_list.txt").c_str(), "w");
  fprintf(fw, "# layer start_ord n rows rank relations zero_gates duplicate_gates start_op end_op\n");
  size_t totRel = 0, layersWith = 0, totGates = 0;
  for (size_t k = 0; k < res.size(); k++) {
    auto& r = res[k]; totGates += r.end - r.start;
    fprintf(fw, "%d %zu %zu %d %d %d %d %d %" PRIu64 " %" PRIu64 "\n", layerId[k], r.start, r.end - r.start, r.nrows, r.rank, r.nrel, r.nzero, r.ndup, opIdx[r.start], opIdx[r.end - 1]);
    totRel += r.nrel; if (r.nrel) layersWith++;
    for (auto& rel : r.rels) {
      fprintf(fr, "L %d size %zu ops:", layerId[k], rel.size()); for (u32 g : rel) fprintf(fr, " %" PRIu64, opIdx[g]);
      fprintf(fr, " ord:"); for (u32 g : rel) fprintf(fr, " %u", g); fprintf(fr, "\n");
    }
  }
  fclose(fw); fclose(fr);
  printf("SUMMARY layers analysed %zu (gates %zu), layers with a non-trivial same-layer product relation %zu, total relations (= exact count of removable Toffolis on valid inputs, upper bound) %zu\n", res.size(), totGates, layersWith, totRel);
  return 0;
}
