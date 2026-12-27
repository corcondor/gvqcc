// reloc (own tool, w_push34): find HMR (measure) outcomes whose conditioned operations can all be removed because the
// measured value reappears later as a XOR of wires, so the phase can be paid with free Z gates there.
// usage: reloc in.kmb batches.bin nsnap nthreads out.txt
// batches.bin: u32 NB, then NB records of (840 syndrome words + 49140 mask words + 1 phase word), u64 each.
#include "kmbm.h"
#include <algorithm>
#include <cinttypes>
#include <thread>
#include <mutex>
#include <chrono>

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline bool isTof(int b) { return b == OP_CCX || b == OP_CCZ || b == OP_CSWAP; }

struct Ev { u64 op; u32 q, bit; bool top, neg, leak, modified, compound, partial; u32 tof, ops; };

int main(int argc, char** argv) {
  if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq, NB = K.nb;
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  printf("nq %u nb %u nops %" PRIu64 " syn %zu mask %zu\n", NQ, NB, K.nops, sq.size(), eb.size());

  // ---------------- phase A: which operations depend on which measurement outcome
  std::vector<Ev> ev;
  std::vector<i32> writer(NB + 16, -1), tagOf(NB + 16, 0);
  std::vector<std::vector<u32>> tags(1);  // tag 0 = empty set
  auto mkTag = [&](std::vector<u32>& s) -> i32 {
    if (s.empty()) return 0;
    std::sort(s.begin(), s.end()); s.erase(std::unique(s.begin(), s.end()), s.end());
    if (tags.back() == s) return (i32)tags.size() - 1;
    tags.push_back(s); return (i32)tags.size() - 1;
  };
  u64 tofAll = 0, tofUnderHmr = 0;
  {
    struct Sc { i32 w; bool neg; i32 tag; };  // condition captured at push time
    std::vector<Sc> st;
    KDec d(K); KOp o; std::vector<u32> D, inh, nw;
    while (d.next(o)) {
      const u64 i = d.i - 1;
      if (o.base == OP_POP) {
        if (o.op & 128) { const u32 b = o.cond & 0x7fffffffu; st.push_back({writer[b], (o.cond >> 31) != 0, tagOf[b]}); }
        else if (!st.empty()) st.pop_back();
        continue;
      }
      D.clear(); inh.clear();
      auto use = [&](i32 w, bool neg, i32 tg) {
        if (w >= 0) { D.push_back((u32)w); if (neg) ev[w].neg = true; }
        for (u32 e : tags[tg]) inh.push_back(e);
      };
      for (auto& c : st) use(c.w, c.neg, c.tag);
      if (o.hascond) { const u32 b = o.cond & 0x7fffffffu; use(writer[b], (o.cond >> 31) != 0, tagOf[b]); }
      std::sort(D.begin(), D.end()); D.erase(std::unique(D.begin(), D.end()), D.end());
      for (u32 e : inh) if (!std::binary_search(D.begin(), D.end(), e)) ev[e].leak = true;
      int ntop = 0; for (u32 e : D) if (ev[e].top) ntop++;
      const bool tof = isTof(o.base);
      if (tof) { tofAll++; if (ntop) tofUnderHmr++; }
      for (u32 e : D) if (ev[e].top) { ev[e].ops++; if (tof) ev[e].tof++; if (ntop > 1) ev[e].compound = true; }
      if (o.base == OP_HMR || o.base == OP_BS0 || o.base == OP_BS1 || o.base == OP_BINV) {
        nw.clear(); for (u32 e : D) if (ev[e].top) nw.push_back(e);
        const bool conditioned = o.hascond || !st.empty();
        if (o.base == OP_HMR) {
          Ev e{}; e.op = i; e.q = o.q[0]; e.bit = o.bit; e.top = nw.empty(); e.partial = conditioned;
          writer[o.bit] = (i32)ev.size(); ev.push_back(e);
          tagOf[o.bit] = mkTag(nw);
        } else {
          const i32 w = writer[o.bit];
          if (w >= 0) {
            if (!conditioned && o.base != OP_BINV) { writer[o.bit] = -1; tagOf[o.bit] = 0; }
            else { ev[w].modified = true; nw.push_back((u32)w); writer[o.bit] = -1; tagOf[o.bit] = mkTag(nw); }
          } else {
            if (!conditioned && o.base != OP_BINV) tagOf[o.bit] = 0;
            else { for (u32 e : tags[tagOf[o.bit]]) nw.push_back(e); tagOf[o.bit] = mkTag(nw); }
          }
        }
      }
    }
  }
  std::vector<u32> cand;
  u64 candTof = 0, rej[4] = {0};
  for (u32 e = 0; e < ev.size(); e++) {
    const Ev& v = ev[e];
    if (!v.top || !v.tof) continue;
    if (v.neg) rej[0] += v.tof; else if (v.leak) rej[1] += v.tof; else if (v.modified) rej[2] += v.tof; else if (v.compound) rej[3] += v.tof;
    else { cand.push_back(e); candTof += v.tof; }
  }
  printf("phase A: %zu measurements, static toffoli-like %" PRIu64 ", under an outcome %" PRIu64 "; candidates %zu with %" PRIu64
         " static toffolis; rejected neg %" PRIu64 " leak %" PRIu64 " modified %" PRIu64 " compound %" PRIu64 " (%.1fs)\n",
         ev.size(), tofAll, tofUnderHmr, cand.size(), candTof, rej[0], rej[1], rej[2], rej[3], now() - t0);
  {
    std::vector<u32> s = cand; std::sort(s.begin(), s.end(), [&](u32 a, u32 b) { return ev[a].tof > ev[b].tof; });
    for (size_t k = 0; k < s.size() && k < 40; k++) { const Ev& v = ev[s[k]]; printf("  cand e%u op %" PRIu64 " q %u tof %u ops %u %s\n", s[k], v.op, v.q, v.tof, v.ops, v.partial ? "partial" : ""); }
  }
  fflush(stdout);

  // ---------------- phase B: simulate with all outcomes 0 and test span membership
  FILE* fi = fopen(argv[2], "rb"); u32 NBATCH = 0; if (!fi || fread(&NBATCH, 4, 1, fi) != 1) return 2;
  const int W = (int)NBATCH, LANES = 64 * W;
  std::vector<u64> synIn((size_t)sq.size() * W), mIn((size_t)eb.size() * W), phExp(W);
  for (int b = 0; b < W; b++) {
    std::vector<u64> rec(sq.size() + eb.size() + 1);
    if (fread(rec.data(), 8, rec.size(), fi) != rec.size()) return 2;
    for (size_t k = 0; k < sq.size(); k++) synIn[k * W + b] = rec[k];
    for (size_t k = 0; k < eb.size(); k++) mIn[k * W + b] = rec[sq.size() + k];
    phExp[b] = rec.back();
  }
  fclose(fi);
  const u64 NSNAP = strtoull(argv[3], 0, 10); const int NT = atoi(argv[4]);
  u64 first = K.nops; for (u32 e : cand) first = std::min(first, ev[e].op);
  const u64 step = std::max<u64>(1, (K.nops - first) / std::max<u64>(1, NSNAP));
  std::vector<i32> candAt; std::vector<i32> evToC(ev.size(), -1); for (u32 c = 0; c < cand.size(); c++) evToC[cand[c]] = (i32)c;
  struct Hit { u64 t; std::vector<u32> sup; bool cst, found; };
  std::vector<Hit> best(cand.size()); for (auto& h : best) h.found = false;
  std::mutex mu;
  const int CW = (NQ + 1 + 63) / 64;
  auto worker = [&](int tid) {
    std::vector<u64> q((size_t)NQ * W, 0), bits((size_t)(NB + 16) * W, 0), ph(W, 0);
    for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &synIn[k * W], 8 * W);
    for (size_t k = 0; k < eb.size(); k++) memcpy(&bits[(size_t)eb[k] * W], &mIn[k * W], 8 * W);
    std::vector<u64> top(W, ~0ULL), cm(W), vals((size_t)cand.size() * W, 0);
    std::vector<std::vector<u64>> stk;
    std::vector<u8> have(cand.size(), 0), done(cand.size(), 0);
    // basis
    std::vector<i32> piv(LANES); std::vector<u64> bx, bc; std::vector<u64> x(W), c(CW);
    auto reduce = [&](std::vector<u64>& x, std::vector<u64>& c) -> int {
      int w0 = 0;
      for (;;) {
        while (w0 < W && !x[w0]) w0++;
        if (w0 == W) return -1;
        const int p = 64 * w0 + __builtin_ctzll(x[w0]);
        const i32 r = piv[p];
        if (r < 0) return p;
        const u64* y = &bx[(size_t)r * W]; for (int k = w0; k < W; k++) x[k] ^= y[k];
        const u64* cc = &bc[(size_t)r * CW]; for (int k = 0; k < CW; k++) c[k] ^= cc[k];
      }
    };
    auto build = [&](i32 skip) {
      std::fill(piv.begin(), piv.end(), -1); bx.clear(); bc.clear();
      for (u32 s = 0; s <= NQ; s++) {
        if ((i32)s == skip) continue;
        if (s < NQ) memcpy(x.data(), &q[(size_t)s * W], 8 * W); else std::fill(x.begin(), x.end(), ~0ULL);
        std::fill(c.begin(), c.end(), 0); c[s >> 6] |= 1ULL << (s & 63);
        const int p = reduce(x, c);
        if (p >= 0) { piv[p] = (i32)(bx.size() / W); bx.insert(bx.end(), x.begin(), x.end()); bc.insert(bc.end(), c.begin(), c.end()); }
      }
    };
    auto test = [&](u32 ci, u64 t) {
      memcpy(x.data(), &vals[(size_t)ci * W], 8 * W); std::fill(c.begin(), c.end(), 0);
      if (reduce(x, c) >= 0) return;
      Hit h; h.t = t; h.found = true; h.cst = (c[NQ >> 6] >> (NQ & 63)) & 1;
      for (u32 s = 0; s < NQ; s++) if ((c[s >> 6] >> (s & 63)) & 1) h.sup.push_back(s);
      done[ci] = 1;
      std::lock_guard<std::mutex> g(mu);
      Hit& b = best[ci];
      if (!b.found || h.sup.size() < b.sup.size() || (h.sup.size() == b.sup.size() && h.t < b.t)) b = h;
    };
    KDec d(K); KOp o; u64 nextSnap = first + (u64)tid * step; const u64 stride = (u64)NT * step;
    auto bitp = [&](u32 b) { return &bits[(size_t)b * W]; };
    while (d.next(o)) {
      const u64 i = d.i - 1;
      if (i >= nextSnap && stk.empty()) {  // inserted gates must sit outside every condition scope
        bool any = false; for (u32 ci = 0; ci < cand.size(); ci++) if (have[ci] && !done[ci]) { any = true; break; }
        if (any) { build(-1); for (u32 ci = 0; ci < cand.size(); ci++) if (have[ci] && !done[ci]) test(ci, i); }
        nextSnap += stride;
        if (tid == 0 && ((nextSnap - first) / stride) % 500 == 0) { size_t nf = 0; { std::lock_guard<std::mutex> g(mu); for (auto& b : best) nf += b.found; } fprintf(stderr, "op %" PRIu64 " found %zu (%.1fs)\n", i, nf, now() - t0); }
      }
      if (o.base == OP_POP) {
        if (o.op & 128) { stk.push_back(top); const u64* b = bitp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= b[k] ^ inv; }
        else if (!stk.empty()) { top = stk.back(); stk.pop_back(); }
        continue;
      }
      if (o.hascond) { const u64* b = bitp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (b[k] ^ inv); }
      else cm = top;
      u64* a = o.nq >= 1 ? &q[(size_t)o.q[0] * W] : nullptr;
      u64* bq = o.nq >= 2 ? &q[(size_t)o.q[1] * W] : nullptr;
      u64* cq = o.nq >= 3 ? &q[(size_t)o.q[2] * W] : nullptr;
      switch (o.base) {
        case OP_CCX: for (int k = 0; k < W; k++) cq[k] ^= a[k] & bq[k] & cm[k]; break;
        case OP_CCZ: for (int k = 0; k < W; k++) ph[k] ^= a[k] & bq[k] & cq[k] & cm[k]; break;
        case OP_CSWAP: for (int k = 0; k < W; k++) { const u64 y = (bq[k] ^ cq[k]) & a[k] & cm[k]; bq[k] ^= y; cq[k] ^= y; } break;
        case OP_CX: for (int k = 0; k < W; k++) bq[k] ^= a[k] & cm[k]; break;
        case OP_CZ: for (int k = 0; k < W; k++) ph[k] ^= a[k] & bq[k] & cm[k]; break;
        case OP_SWAP: for (int k = 0; k < W; k++) { const u64 y = (a[k] ^ bq[k]) & cm[k]; a[k] ^= y; bq[k] ^= y; } break;
        case OP_Z: for (int k = 0; k < W; k++) ph[k] ^= a[k] & cm[k]; break;
        case OP_X: for (int k = 0; k < W; k++) a[k] ^= cm[k]; break;
        case OP_R: for (int k = 0; k < W; k++) a[k] &= ~cm[k]; break;
        case OP_NEG: for (int k = 0; k < W; k++) ph[k] ^= cm[k]; break;
        case OP_BS0: { u64* b = bitp(o.bit); for (int k = 0; k < W; k++) b[k] &= ~cm[k]; } break;
        case OP_BS1: { u64* b = bitp(o.bit); for (int k = 0; k < W; k++) b[k] |= cm[k]; } break;
        case OP_BINV: { u64* b = bitp(o.bit); for (int k = 0; k < W; k++) b[k] ^= cm[k]; } break;
        case OP_HMR: {
          // find whether this measurement is a candidate
          static thread_local size_t evp = 0;
          while (evp < ev.size() && ev[evp].op < i) evp++;
          if (evp < ev.size() && ev[evp].op == i && evToC[evp] >= 0) {
            const u32 ci = (u32)evToC[evp];
            memcpy(&vals[(size_t)ci * W], a, 8 * W); have[ci] = 1;
            if (tid == (int)(ci % NT) && stk.empty()) { build((i32)o.q[0]); test(ci, i); }
          }
          u64* b = bitp(o.bit); for (int k = 0; k < W; k++) { a[k] &= ~cm[k]; b[k] &= ~cm[k]; }
        } break;
        default: fprintf(stderr, "unknown op %u at %" PRIu64 "\n", o.base, i); exit(3);
      }
    }
    bool any = false; for (u32 ci = 0; ci < cand.size(); ci++) if (have[ci] && !done[ci]) { any = true; break; }
    if (any && tid == 0) { build(-1); for (u32 ci = 0; ci < cand.size(); ci++) if (have[ci] && !done[ci]) test(ci, K.nops); }
    if (tid == 0) {
      u64 bad = 0, junk = 0, perr = 0; std::vector<u8> isS(NQ, 0); for (u32 s : sq) isS[s] = 1;
      for (size_t k = 0; k < sq.size(); k++) for (int w = 0; w < W; w++) bad |= q[(size_t)sq[k] * W + w] ^ synIn[k * W + w];
      for (u32 s = 0; s < NQ; s++) if (!isS[s]) for (int w = 0; w < W; w++) junk |= q[(size_t)s * W + w];
      for (int w = 0; w < W; w++) perr |= ph[w] ^ phExp[w];
      printf("sanity (all outcomes 0): syndrome diff %d ancilla junk %d phase diff %d\n", bad != 0, junk != 0, perr != 0);
    }
  };
  std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(worker, t);
  for (auto& t : th) t.join();
  FILE* fo = fopen(argv[5], "w");
  u64 hitTof = 0, nh = 0;
  for (u32 ci = 0; ci < cand.size(); ci++) if (best[ci].found) {
    const Ev& v = ev[cand[ci]]; const Hit& h = best[ci]; nh++; hitTof += v.tof;
    fprintf(fo, "HIT e%u hmr_op %" PRIu64 " q %u bit %u tof %u ops %u partial %d at %" PRIu64 " const %d nsup %zu sup", cand[ci], v.op, v.q, v.bit, v.tof, v.ops, v.partial, h.t, h.cst, h.sup.size());
    for (u32 s : h.sup) fprintf(fo, " %u", s);
    fprintf(fo, "\n");
  }
  fclose(fo);
  printf("hits %" PRIu64 " of %zu candidates, static toffolis removable %" PRIu64 " of %" PRIu64 " (%.1fs)\n", nh, cand.size(), hitTof, candTof, now() - t0);
  return 0;
}
