// prove (own tool, w_push34): exact local proofs that a paid gate is constant.
// For gate at op i and window start s (a depth-0 position, s <= i-L): backward cone of the gate's operands;
// free variables = cone qubits not statically zero at s, cone bits, and HMR coins feeding cone bits.
// Exhaustive evaluation over all 2^n assignments (n <= NMAX) proves the property for every state (so for every input).
// property: P product zero (CCX/CCZ), A a=>b, B b=>a, S cswap never acts.  usage: prove circuit.kmb list.txt out.tsv nthreads
#include "kmbm.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cinttypes>
#include <mutex>
#include <thread>
#include <unordered_map>
#include <unordered_set>

static const int W = 64, LANES = 64 * W, NMAX = 30;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Op { u8 op; u32 q[3]; u32 bit, cond; };
struct Q { u64 i; char t; std::vector<u32> comb; };

int main(int argc, char** argv) {
  if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
  const double t0 = now();
  std::vector<Op> ops; std::vector<u8> isS; u32 NQ, NB;
  { Kmb K; K.load(argv[1]); NQ = K.nq; NB = K.nb + 16; ops.reserve(K.nops);
    isS.assign(NQ, 0);
    for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) isS[id & 0x7fffffffu] = 1;
    KDec d(K); KOp o;
    while (d.next(o)) { Op x; x.op = o.op; memcpy(x.q, o.q, 12); x.bit = o.bit; x.cond = o.cond; ops.push_back(x); } }
  printf("loaded %zu ops (%.0f s)\n", ops.size(), now() - t0); fflush(stdout);
  std::vector<Q> qs; { FILE* f = fopen(argv[2], "r"); static char line[1 << 16];
    while (fgets(line, sizeof line, f)) { char* e = nullptr; const u64 i = strtoull(line, &e, 10); while (*e == ' ') e++; if (e == line || !*e || *e == '\n') continue; Q x{i, *e, {}}; e++;
      for (;;) { char* n = nullptr; const unsigned long v = strtoul(e, &n, 10); if (n == e) break; x.comb.push_back((u32)v); e = n; }
      qs.push_back(x); }
    fclose(f); }
  // static zero snapshots every SNAP ops, and depth-0 positions
  const u64 SNAP = 1 << 16;
  std::vector<std::vector<u64>> snaps; std::vector<u8> d0(ops.size(), 0);
  { std::vector<u8> z(NQ, 1); for (u32 q = 0; q < NQ; q++) if (isS[q]) z[q] = 0;
    int depth = 0;
    for (u64 i = 0; i < ops.size(); i++) {
      if (i % SNAP == 0) { std::vector<u64> v((NQ + 63) / 64, 0); for (u32 q = 0; q < NQ; q++) if (z[q]) v[q >> 6] |= 1ULL << (q & 63); snaps.push_back(v); }
      const Op& o = ops[i]; const u8 b = o.op & 127; const bool hc = o.op & 128;
      d0[i] = depth == 0;
      if (b == OP_POP) { if (hc) depth++; else if (depth) depth--; continue; }
      switch (b) {
        case OP_CCX: z[o.q[2]] = 0; break;
        case OP_CSWAP: z[o.q[1]] = 0; z[o.q[2]] = 0; break;
        case OP_CX: z[o.q[1]] = 0; break;
        case OP_X: z[o.q[0]] = 0; break;
        case OP_SWAP: if (!hc && !depth) std::swap(z[o.q[0]], z[o.q[1]]); else z[o.q[0]] = z[o.q[1]] = (u8)(z[o.q[0]] && z[o.q[1]]); break;
        case OP_R: case OP_HMR: if (!hc && !depth) z[o.q[0]] = 1; break;
        default: break;
      }
    } }
  auto staticZero = [&](u64 s) {
    std::vector<u8> z(NQ, 0); const auto& v = snaps[s / SNAP]; for (u32 q = 0; q < NQ; q++) z[q] = (v[q >> 6] >> (q & 63)) & 1;
    // replay from the snapshot; depth at the snapshot is recovered from d0
    u64 p = s / SNAP * SNAP; u64 back = p; while (back && !d0[back]) back--;
    int depth = 0; for (u64 i = back; i < p; i++) { const u8 b = ops[i].op & 127; if (b == OP_POP) { if (ops[i].op & 128) depth++; else if (depth) depth--; } }
    for (u64 i = p; i < s; i++) {
      const Op& o = ops[i]; const u8 b = o.op & 127; const bool hc = o.op & 128;
      if (b == OP_POP) { if (hc) depth++; else if (depth) depth--; continue; }
      switch (b) {
        case OP_CCX: z[o.q[2]] = 0; break;
        case OP_CSWAP: z[o.q[1]] = 0; z[o.q[2]] = 0; break;
        case OP_CX: z[o.q[1]] = 0; break;
        case OP_X: z[o.q[0]] = 0; break;
        case OP_SWAP: if (!hc && !depth) std::swap(z[o.q[0]], z[o.q[1]]); else z[o.q[0]] = z[o.q[1]] = (u8)(z[o.q[0]] && z[o.q[1]]); break;
        case OP_R: case OP_HMR: if (!hc && !depth) z[o.q[0]] = 1; break;
        default: break;
      }
    }
    return z; };

  struct Res { bool proven = false, sampleOnly = false; u64 L = 0; int n = -1; size_t cone = 0; u64 lastRandomFail = 0; };
  std::vector<Res> res(qs.size());
  std::atomic<size_t> next{0}; std::mutex mu;
  const u64 Ls[] = {40, 200, 1000, 4000, 16000, 64000, 256000, 1000000, 4000000, 16000000, 48000000};
  auto worker = [&]() {
    std::vector<u8> R(NQ), B(NB);
    for (;;) {
      const size_t qi = next++;
      if (qi >= qs.size()) break;
      const u64 gi = qs[qi].i; const char T = qs[qi].t;
      const Op& g = ops[gi];
      Res& r = res[qi];
      const double tg = now();
      for (u64 L : Ls) {
        if (now() - tg > 600) break;
        u64 s = gi > L ? gi - L : 0; while (s && !d0[s]) s--;
        // backward cone
        std::fill(R.begin(), R.end(), 0); std::fill(B.begin(), B.end(), 0);
        R[g.q[0]] = 1; R[g.q[1]] = 1; if (T == 'S' || (g.op & 127) == OP_CCZ || (g.op & 127) == OP_CSWAP) R[g.q[2]] = 1;
        for (u32 c : qs[qi].comb) if (c < NQ) R[c] = 1;
        if (g.op & 128) B[g.cond & 0x7fffffffu] = 1;
        std::vector<u64> rel; std::vector<u8> frames;  // frames: scopes closed inside the window (walking backward)
        std::vector<u32> coinOf;
        int nR = 0;
        for (u64 j = gi; j-- > s;) {
          const Op& o = ops[j]; const u8 b = o.op & 127; const bool hc = o.op & 128;
          if (b == OP_POP) {
            if (!hc) { frames.push_back(0); rel.push_back(j); }
            else {
              if (frames.empty()) { B[o.cond & 0x7fffffffu] = 1; rel.push_back(j); }  // enclosing scope of the gate
              else { const u8 used = frames.back(); frames.pop_back(); rel.push_back(j); if (used) { B[o.cond & 0x7fffffffu] = 1; if (!frames.empty()) frames.back() = 1; } }
            }
            continue;
          }
          const bool top = frames.empty();
          bool use = false;
          switch (b) {
            case OP_CCX: if (R[o.q[2]]) { use = true; R[o.q[0]] = 1; R[o.q[1]] = 1; } break;
            case OP_CX: if (R[o.q[1]]) { use = true; R[o.q[0]] = 1; } break;
            case OP_X: if (R[o.q[0]]) use = true; break;
            case OP_SWAP: if (R[o.q[0]] || R[o.q[1]]) { use = true; if (!hc && top) std::swap(R[o.q[0]], R[o.q[1]]); else { R[o.q[0]] = 1; R[o.q[1]] = 1; } } break;
            case OP_CSWAP: if (R[o.q[1]] || R[o.q[2]]) { use = true; R[o.q[0]] = R[o.q[1]] = R[o.q[2]] = 1; } break;
            case OP_R: if (R[o.q[0]]) { use = true; if (!hc && top) R[o.q[0]] = 0; } break;
            case OP_HMR: {
              const bool qr = R[o.q[0]], br = B[o.bit];
              if (qr || br) { use = true; if (qr && !hc && top) R[o.q[0]] = 0; if (br && !hc && top) B[o.bit] = 0; }
            } break;
            case OP_BS0: case OP_BS1: if (B[o.bit]) { use = true; if (!hc && top) B[o.bit] = 0; } break;
            case OP_BINV: if (B[o.bit]) use = true; break;
            default: break;
          }
          if (use) { if (hc) B[o.cond & 0x7fffffffu] = 1; if (!frames.empty()) frames.back() = 1; rel.push_back(j); }
        }
        std::reverse(rel.begin(), rel.end());
        const std::vector<u8> z = staticZero(s);
        std::vector<u32> vq, vb; for (u32 q = 0; q < NQ; q++) if (R[q] && !z[q]) vq.push_back(q);
        for (u32 bb = 0; bb < NB; bb++) if (B[bb]) vb.push_back(bb);
        std::vector<u64> coins; for (u64 j : rel) if ((ops[j].op & 127) == OP_HMR) coins.push_back(j);
        const int n = (int)(vq.size() + vb.size() + coins.size());
        if (n > 4000) break;
        // evaluator: mode 0 random lanes, mode 1 exhaustive chunk
        std::vector<int> qslot(NQ, -1), bslot(NB, -1);
        int ns = 0; auto qsl = [&](u32 q) { if (qslot[q] < 0) qslot[q] = ns++; return qslot[q]; };
        std::vector<u32> allQ, allB;
        { std::vector<u8> sq(NQ, 0), sb(NB, 0);
          auto uq = [&](u32 q) { if (!sq[q]) { sq[q] = 1; allQ.push_back(q); } };
          auto ub = [&](u32 b) { if (!sb[b]) { sb[b] = 1; allB.push_back(b); } };
          for (u64 j : rel) { const Op& o = ops[j]; const u8 b = o.op & 127; const int cat = (o.op >> 4) & 3;
            if (b != OP_POP) { for (int k = 0; k < cat; k++) uq(o.q[k]); if (o.op & 64) ub(o.bit); }
            if (o.op & 128) ub(o.cond & 0x7fffffffu); }
          uq(g.q[0]); uq(g.q[1]); if (T == 'S' || (g.op & 127) == OP_CCZ || (g.op & 127) == OP_CSWAP) uq(g.q[2]); if (g.op & 128) ub(g.cond & 0x7fffffffu);
          for (u32 c : qs[qi].comb) if (c < NQ) uq(c);
          for (u32 q : vq) uq(q); for (u32 b : vb) ub(b); }
        std::vector<int> qi_(NQ, -1), bi_(NB, -1);
        for (size_t k = 0; k < allQ.size(); k++) qi_[allQ[k]] = (int)k;
        for (size_t k = 0; k < allB.size(); k++) bi_[allB[k]] = (int)k;
        std::vector<u64> Qv(allQ.size() * W), Bv(allB.size() * W);
        auto run = [&](u64 chunk, bool exhaustive, u64 seed, u64& execLanes) -> bool {
          std::fill(Qv.begin(), Qv.end(), 0); std::fill(Bv.begin(), Bv.end(), 0);
          int var = 0;
          auto fill = [&](u64* dst, int v) {
            for (int w = 0; w < W; w++) {
              if (!exhaustive) dst[w] = mix(seed + (u64)v * 0x9E3779B97F4A7C15ULL + (u64)w * 0xD1B54A32D192ED03ULL);
              else {
                const u64 base = chunk * LANES + (u64)w * 64;
                if (v < 6) { static const u64 P[6] = {0xAAAAAAAAAAAAAAAAULL, 0xCCCCCCCCCCCCCCCCULL, 0xF0F0F0F0F0F0F0F0ULL, 0xFF00FF00FF00FF00ULL, 0xFFFF0000FFFF0000ULL, 0xFFFFFFFF00000000ULL}; dst[w] = P[v]; }
                else dst[w] = ((base >> v) & 1) ? ~0ULL : 0;
              }
            } };
          for (u32 q : vq) fill(&Qv[(size_t)qi_[q] * W], var++);
          for (u32 b : vb) fill(&Bv[(size_t)bi_[b] * W], var++);
          const int coinBase = var;
          int coinK = 0;
          u64 top[W], cm[W]; for (int w = 0; w < W; w++) top[w] = ~0ULL;
          std::vector<std::array<u64, W>> stk;
          for (u64 j : rel) {
            const Op& o = ops[j]; const u8 b = o.op & 127; const bool hc = o.op & 128;
            if (b == OP_POP) {
              if (hc) { std::array<u64, W> a; memcpy(a.data(), top, 8 * W); stk.push_back(a); const u64* bb = &Bv[(size_t)bi_[o.cond & 0x7fffffffu] * W]; const u64 inv = (o.cond >> 31) ? ~0ULL : 0; if (bi_[o.cond & 0x7fffffffu] >= 0) for (int w = 0; w < W; w++) top[w] &= bb[w] ^ inv; }
              else if (!stk.empty()) { memcpy(top, stk.back().data(), 8 * W); stk.pop_back(); }
              continue;
            }
            if (hc) { const u64* bb = &Bv[(size_t)bi_[o.cond & 0x7fffffffu] * W]; const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int w = 0; w < W; w++) cm[w] = top[w] & (bb[w] ^ inv); }
            else memcpy(cm, top, 8 * W);
            auto QQ = [&](int k) { return &Qv[(size_t)qi_[o.q[k]] * W]; };
            switch (b) {
              case OP_CCX: { u64 *a = QQ(0), *c = QQ(1), *t = QQ(2); for (int w = 0; w < W; w++) t[w] ^= a[w] & c[w] & cm[w]; } break;
              case OP_CX: { u64 *a = QQ(0), *t = QQ(1); for (int w = 0; w < W; w++) t[w] ^= a[w] & cm[w]; } break;
              case OP_X: { u64* a = QQ(0); for (int w = 0; w < W; w++) a[w] ^= cm[w]; } break;
              case OP_SWAP: { u64 *a = QQ(0), *c = QQ(1); for (int w = 0; w < W; w++) { const u64 y = (a[w] ^ c[w]) & cm[w]; a[w] ^= y; c[w] ^= y; } } break;
              case OP_CSWAP: { u64 *c = QQ(0), *x = QQ(1), *y = QQ(2); for (int w = 0; w < W; w++) { const u64 d = (x[w] ^ y[w]) & c[w] & cm[w]; x[w] ^= d; y[w] ^= d; } } break;
              case OP_R: { u64* a = QQ(0); for (int w = 0; w < W; w++) a[w] &= ~cm[w]; } break;
              case OP_HMR: {
                u64* a = QQ(0); u64 coin[W]; fill(coin, coinBase + coinK); coinK++;
                u64* bb = &Bv[(size_t)bi_[o.bit] * W];
                for (int w = 0; w < W; w++) { a[w] &= ~cm[w]; bb[w] = (bb[w] & ~cm[w]) | (coin[w] & cm[w]); }
              } break;
              case OP_BS0: { u64* bb = &Bv[(size_t)bi_[o.bit] * W]; for (int w = 0; w < W; w++) bb[w] &= ~cm[w]; } break;
              case OP_BS1: { u64* bb = &Bv[(size_t)bi_[o.bit] * W]; for (int w = 0; w < W; w++) bb[w] |= cm[w]; } break;
              case OP_BINV: { u64* bb = &Bv[(size_t)bi_[o.bit] * W]; for (int w = 0; w < W; w++) bb[w] ^= cm[w]; } break;
              default: break;
            }
          }
          if (g.op & 128) { const u64* bb = &Bv[(size_t)bi_[g.cond & 0x7fffffffu] * W]; const u64 inv = (g.cond >> 31) ? ~0ULL : 0; for (int w = 0; w < W; w++) cm[w] = top[w] & (bb[w] ^ inv); }
          else memcpy(cm, top, 8 * W);
          const u64* a = &Qv[(size_t)qi_[g.q[0]] * W]; const u64* c = &Qv[(size_t)qi_[g.q[1]] * W];
          const u64* t = (T == 'S' || (g.op & 127) == OP_CCZ || (g.op & 127) == OP_CSWAP) ? &Qv[(size_t)qi_[g.q[2]] * W] : nullptr;
          u64 bad = 0;
          for (int w = 0; w < W; w++) {
            execLanes |= cm[w];
            if (T == 'L') { u64 v = (g.op & 127) == OP_CSWAP ? a[w] & (c[w] ^ t[w]) : a[w] & c[w]; for (u32 k : qs[qi].comb) v ^= k < NQ ? Qv[(size_t)qi_[k] * W + w] : ~0ULL; bad |= v & cm[w]; }
            else if (T == 'S') bad |= a[w] & (c[w] ^ t[w]) & cm[w];
            else if (T == 'A') bad |= a[w] & ~c[w] & cm[w];
            else if (T == 'B') bad |= c[w] & ~a[w] & cm[w];
            else if (t) bad |= a[w] & c[w] & t[w] & cm[w];
            else bad |= a[w] & c[w] & cm[w];
          }
          return bad == 0; };
        u64 ex = 0; bool ok = true;
        for (int k = 0; k < 4 && ok; k++) ok = run(0, false, mix(0xABCD + gi * 31 + k * 7 + L), ex);
        if (!ok) { r.lastRandomFail = L; if (s == 0) break; continue; }
        if (!ex) continue;
        if (n <= NMAX) {
          const u64 chunks = n <= 12 ? 1 : (1ULL << (n - 12));
          bool all = true; for (u64 c = 0; c < chunks && all; c++) all = run(c, true, 0, ex);
          if (all) { r.proven = true; r.L = L; r.n = n; r.cone = rel.size(); break; }
          r.lastRandomFail = L;
        } else if (!r.sampleOnly) {
          r.sampleOnly = true; r.L = L; r.n = n; r.cone = rel.size();
          // dump the cone for an external SAT proof
          char nmb[256]; snprintf(nmb, sizeof nmb, "%s.cone%" PRIu64, argv[3], gi);
          FILE* cf = fopen(nmb, "w");
          fprintf(cf, "G %c %u %u %u %u %u %u", T, (u32)(g.op & 127), g.q[0], g.q[1], g.q[2], (u32)((g.op & 128) != 0), g.cond);
          for (u32 c : qs[qi].comb) fprintf(cf, " %u", c);
          fprintf(cf, "\nN %u\n", NQ);
          for (u32 q = 0; q < NQ; q++) if (z[q]) fprintf(cf, "Z %u\n", q);
          for (u64 j : rel) { const Op& o = ops[j]; fprintf(cf, "O %u %u %u %u %u %u %u\n", (u32)(o.op & 127), (u32)o.op, o.q[0], o.q[1], o.q[2], o.bit, o.cond); }
          fclose(cf);
        }
        if (s == 0) break;
      }
      std::lock_guard<std::mutex> lk(mu);
      printf("gate %" PRIu64 " %c: %s L %" PRIu64 " vars %d cone %zu (random fail up to L %" PRIu64 ", %.1f s)\n", gi, T,
             r.proven ? "PROVEN" : r.sampleOnly ? "random-only" : "not-shown", r.L, r.n, r.cone, r.lastRandomFail, now() - tg);
      fflush(stdout);
    }
  };
  std::vector<std::thread> th; for (int t = 0; t < atoi(argv[4]); t++) th.emplace_back(worker);
  for (auto& t : th) t.join();
  FILE* out = fopen(argv[3], "w");
  size_t np = 0, ns = 0, nn = 0;
  for (size_t k = 0; k < qs.size(); k++) { const Res& r = res[k]; (r.proven ? np : r.sampleOnly ? ns : nn)++; fprintf(out, "%" PRIu64 " %c %s %" PRIu64 " %d %zu\n", qs[k].i, qs[k].t, r.proven ? "proven" : r.sampleOnly ? "random" : "none", r.L, r.n, r.cone); }
  fclose(out);
  printf("proven %zu, random-state-only %zu, not shown %zu (%.0f s)\n", np, ns, nn, now() - t0);
  return 0;
}
