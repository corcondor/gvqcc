// cse (own tool, w_push34): compute-once rewrite of repeated Toffolis under classical control.
// Static rule: CCX gates with the same control qubits {a,b}, with neither a nor b written in between, compute the same bit a&b
// at every one of them.  If their expected execution count exceeds 1, compute s = a&b once on a spare qubit that is
// statically zero and untouched over the interval, turn each member CCX(a,b->t) into CX(s->t) under the SAME condition,
// and erase s afterwards by HMR + CZ(a,b) conditioned on the outcome.  No other op changes.
// usage: cse in.kmb antilog.txt weights.txt out.kmb hmrmap.bin plan.tsv [maxGroups]
#include "kmbm.h"
#include <algorithm>
#include <array>
#include <cinttypes>
#include <cmath>
#include <unordered_map>

static const int W = 64, LANES = 64 * W;
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };
typedef std::array<u64, 15> QSet;  // up to 960 qubits
static inline void qadd(QSet& s, u32 q) { s[q >> 6] |= 1ULL << (q & 63); }
static inline bool qhas(const QSet& s, u32 q) { return (s[q >> 6] >> (q & 63)) & 1; }

struct Member { u64 op; float ex; u32 t; };
struct Group { u32 a, b; u64 ins; std::vector<Member> m; size_t committed = 0; u64 committedHmr = ~0ULL; };
struct Cand { u32 a, b; u64 ins, hmr; std::vector<u64> ops; double gain, ex; QSet zeroAt{}, used{}; int spare = -1; };

int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage\n"); return 1; }
  Kmb K; K.load(argv[1]);
  const size_t maxGroups = argc > 7 ? strtoull(argv[7], 0, 10) : (size_t)-1;
  const u32 NQ = K.nq;
  std::vector<u32> alog; { FILE* f = fopen(argv[2], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[3], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  std::vector<u32> sq, eb;
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; K.regs.count("E" + std::to_string(j)); j++) for (u32 id : K.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  QSet isInput{}; for (u32 id : sq) qadd(isInput, id);
  // simulator state for execution fractions
  std::vector<u64> q((size_t)NQ * W, 0), bits((size_t)(K.nb + 16) * W, 0);
  {
    std::vector<u64> syn(sq.size() * (size_t)W, 0), mk(eb.size() * (size_t)W);
    Rng g{mix(0x5EED2027ULL)};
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
    }
    for (size_t k = 0; k < sq.size(); k++) memcpy(&q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
    for (size_t k = 0; k < eb.size(); k++) memcpy(&bits[(size_t)eb[k] * W], &mk[k * W], 8 * W);
  }
  // pass 1: find groups
  std::vector<Cand> C;
  std::unordered_map<u64, Group> open;           // key a<b
  std::vector<std::vector<u64>> byQ(NQ);          // keys per qubit
  std::vector<u64> lastWrite(NQ, 0);             // op index + 1 of last write
  u64 lastDepth0 = 0; int depth = 0;
  std::vector<u64> pending;                        // groups with a member since the last position outside all scopes
  u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
  std::vector<std::vector<u64>> stk;
  double paidTotal = 0; u64 nStatic = 0;
  auto closeKey = [&](u64 key) {
    auto it = open.find(key);
    if (it == open.end()) return;
    Group& g = it->second;
    if (g.committed >= 2) {
      double ex = 0; std::vector<u64> ops;
      for (size_t j = 0; j < g.committed; j++) { ex += g.m[j].ex; ops.push_back(g.m[j].op); }
      if (ex > 1.05) { Cand c; c.a = g.a; c.b = g.b; c.ins = g.ins; c.hmr = g.committedHmr; c.ops = ops; c.ex = ex; c.gain = ex - 1.0; C.push_back(c); }
    }
    open.erase(it);
  };
  auto wrote = [&](u32 w, u64 i) {
    for (u64 key : byQ[w]) closeKey(key);
    byQ[w].clear();
    lastWrite[w] = i + 1;
  };
  {
    KDec d(K); KOp o;
    auto bp = [&](u32 bb) { return &bits[(size_t)bb * W]; };
    while (d.next(o)) {
      const u64 i = d.i - 1;
      if (depth == 0) {
        lastDepth0 = i;                           // position "before op i" is outside every scope
        for (u64 key : pending) {
          auto it = open.find(key); if (it == open.end()) continue;
          Group& g = it->second;
          if (!g.m.empty() && g.m.back().op < i) { g.committed = g.m.size(); g.committedHmr = i; }
        }
        pending.clear();
      }
      if (o.base == OP_POP) {
        if (o.op & 128) { depth++; stk.emplace_back(top, top + W); const u64* bb = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= bb[k] ^ inv; }
        else if (!stk.empty()) { depth--; memcpy(top, stk.back().data(), 8 * W); stk.pop_back(); }
        continue;
      }
      if (o.hascond) { const u64* bb = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (bb[k] ^ inv); }
      else memcpy(cm, top, 8 * W);
      u64* a = o.nq >= 1 ? &q[(size_t)o.q[0] * W] : nullptr;
      u64* c1 = o.nq >= 2 ? &q[(size_t)o.q[1] * W] : nullptr;
      u64* c2 = o.nq >= 3 ? &q[(size_t)o.q[2] * W] : nullptr;
      if (o.base == OP_CCX || o.base == OP_CCZ || o.base == OP_CSWAP) {
        int ex = 0; for (int k = 0; k < W; k++) ex += __builtin_popcountll(cm[k]);
        paidTotal += (double)ex / LANES; nStatic++;
        if (o.base == OP_CCX) {
          const u32 x = std::min(o.q[0], o.q[1]), y = std::max(o.q[0], o.q[1]);
          const u64 key = (u64)x * 4096 + y;
          // writing the target closes groups that use it as a control (before this gate joins its own group)
          wrote(o.q[2], i);
          auto it = open.find(key);
          if (it == open.end() && lastWrite[x] <= lastDepth0 && lastWrite[y] <= lastDepth0) {
            Group g; g.a = x; g.b = y; g.ins = lastDepth0;
            it = open.emplace(key, g).first; byQ[x].push_back(key); byQ[y].push_back(key);
          }
          if (it != open.end()) { it->second.m.push_back({i, (float)((double)ex / LANES), o.q[2]}); pending.push_back(key); }
        }
      }
      switch (o.base) {
        case OP_CCX: for (int k = 0; k < W; k++) c2[k] ^= a[k] & c1[k] & cm[k]; break;
        case OP_CCZ: break;
        case OP_CSWAP: wrote(o.q[1], i); wrote(o.q[2], i); for (int k = 0; k < W; k++) { const u64 yy = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= yy; c2[k] ^= yy; } break;
        case OP_CX: wrote(o.q[1], i); for (int k = 0; k < W; k++) c1[k] ^= a[k] & cm[k]; break;
        case OP_CZ: break;
        case OP_SWAP: wrote(o.q[0], i); wrote(o.q[1], i); for (int k = 0; k < W; k++) { const u64 yy = (a[k] ^ c1[k]) & cm[k]; a[k] ^= yy; c1[k] ^= yy; } break;
        case OP_Z: break;
        case OP_X: wrote(o.q[0], i); for (int k = 0; k < W; k++) a[k] ^= cm[k]; break;
        case OP_R: wrote(o.q[0], i); for (int k = 0; k < W; k++) a[k] &= ~cm[k]; break;
        case OP_NEG: break;
        case OP_BS0: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] &= ~cm[k]; } break;
        case OP_BS1: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] |= cm[k]; } break;
        case OP_BINV: { u64* bb = bp(o.bit); for (int k = 0; k < W; k++) bb[k] ^= cm[k]; } break;
        case OP_HMR: {
          wrote(o.q[0], i);
          const u64 base = mix(0xC0FFEE) + i * 0xD1B54A32D192ED03ULL; u64* bb = bp(o.bit);
          for (int k = 0; k < W; k++) { const u64 r = mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (r & cm[k]); }
        } break;
        default: fprintf(stderr, "unknown op %u\n", o.base); return 3;
      }
    }
    for (u64 key : pending) { auto it = open.find(key); if (it != open.end() && depth == 0) { it->second.committed = it->second.m.size(); it->second.committedHmr = K.nops; } }
    std::vector<u64> keys; for (auto& kv : open) keys.push_back(kv.first);
    for (u64 key : keys) closeKey(key);
  }
  double potential = 0; u64 nm = 0; for (auto& c : C) { potential += c.gain; nm += c.ops.size(); }
  printf("static paid %" PRIu64 ", mean executed paid (4096 lanes) %.1f\n", nStatic, paidTotal);
  printf("groups with expected executions > 1.05: %zu (member gates %" PRIu64 "), potential saving %.1f executed paid\n", C.size(), nm, potential);
  if (C.empty()) return 0;
  // pass 2: zero-flags at each insert point and qubits referenced over each interval
  std::vector<int> order(C.size()); for (size_t j = 0; j < C.size(); j++) order[j] = (int)j;
  std::vector<int> byIns = order;
  std::sort(byIns.begin(), byIns.end(), [&](int x, int y) { return C[x].ins < C[y].ins; });
  {
    QSet zeroed{}; for (u32 w = 0; w < NQ; w++) if (!qhas(isInput, w)) qadd(zeroed, w);
    std::vector<int> active; size_t si = 0;
    KDec d(K); KOp o; int dp = 0;
    while (d.next(o)) {
      const u64 i = d.i - 1;
      while (si < byIns.size() && C[byIns[si]].ins == i) { C[byIns[si]].zeroAt = zeroed; active.push_back(byIns[si]); si++; }
      for (size_t k = 0; k < active.size();) { if (C[active[k]].hmr <= i) { active[k] = active.back(); active.pop_back(); } else k++; }
      if (o.base == OP_POP) { if (o.op & 128) dp++; else if (dp) dp--; continue; }
      const int nqq = o.nq;
      if (!active.empty()) for (int k : active) for (int t = 0; t < nqq; t++) qadd(C[k].used, o.q[t]);
      auto unz = [&](u32 w) { zeroed[w >> 6] &= ~(1ULL << (w & 63)); };
      switch (o.base) {
        case OP_X: unz(o.q[0]); break;
        case OP_CX: unz(o.q[1]); break;
        case OP_SWAP: unz(o.q[0]); unz(o.q[1]); break;
        case OP_CCX: unz(o.q[2]); break;
        case OP_CSWAP: unz(o.q[1]); unz(o.q[2]); break;
        case OP_R: case OP_HMR: if (!o.hascond && dp == 0) qadd(zeroed, o.q[0]); break;
        default: break;
      }
    }
  }
  // greedy spare assignment, largest gain first
  std::vector<int> g = order; std::sort(g.begin(), g.end(), [&](int x, int y) { return C[x].gain > C[y].gain; });
  std::vector<std::vector<std::pair<u64, u64>>> spareBusy(NQ), ctrlBusy(NQ);
  size_t nTake = 0; double saving = 0; u64 noSpare = 0; std::vector<int> taken;
  std::unordered_map<u64, int> opUsed;
  auto overlaps = [&](const std::vector<std::pair<u64, u64>>& v, u64 lo, u64 hi) { for (auto& iv : v) if (!(iv.second < lo || iv.first > hi)) return true; return false; };
  for (int j : g) {
    Cand& c = C[j];
    if (nTake >= maxGroups) break;
    bool clash = false; for (u64 op : c.ops) if (opUsed.count(op)) { clash = true; break; }
    if (clash || overlaps(spareBusy[c.a], c.ins, c.hmr) || overlaps(spareBusy[c.b], c.ins, c.hmr)) continue;
    for (u32 s = 0; s < NQ; s++) {
      if (!qhas(c.zeroAt, s) || qhas(c.used, s) || qhas(isInput, s)) continue;
      if (overlaps(spareBusy[s], c.ins, c.hmr) || overlaps(ctrlBusy[s], c.ins, c.hmr)) continue;
      c.spare = (int)s; spareBusy[s].push_back({c.ins, c.hmr}); break;
    }
    if (c.spare < 0) { noSpare++; continue; }
    ctrlBusy[c.a].push_back({c.ins, c.hmr}); ctrlBusy[c.b].push_back({c.ins, c.hmr});
    for (u64 op : c.ops) opUsed[op] = j;
    nTake++; saving += c.gain; taken.push_back(j);
  }
  printf("taken groups %zu (no spare for %" PRIu64 "), expected saving %.1f executed paid\n", nTake, noSpare, saving);
  { FILE* f = fopen(argv[6], "w");
    for (int j : g) { const Cand& c = C[j]; fprintf(f, "G a %u b %u ins %" PRIu64 " hmr %" PRIu64 " members %zu ex %.3f spare %d first %" PRIu64 "\n", c.a, c.b, c.ins, c.hmr, c.ops.size(), c.ex, c.spare, c.ops.front()); }
    fclose(f); }
  if (taken.empty()) return 0;
  // pass 3: rewrite
  std::unordered_map<u64, std::vector<int>> insMap, hmrMap;
  for (int j : taken) { insMap[C[j].ins].push_back(j); hmrMap[C[j].hmr].push_back(j); }
  std::vector<u8> s1; std::vector<u32> s2, s3, s4, s5, s6, s7, s8, s9; std::vector<u64> map;
  s1.reserve(K.nops + 100000);
  auto emit = [&](u8 op, const u32* qq, bool hasbit, u32 bit, bool hascond, u32 cond) {
    s1.push_back(op);
    const int cat = (op >> 4) & 3;
    if (cat == 3) { s2.push_back(qq[0]); s3.push_back(qq[1]); s4.push_back(qq[2]); }
    else if (cat == 2) { s5.push_back(qq[0]); s6.push_back(qq[1]); }
    else if (cat == 1) s7.push_back(qq[0]);
    if (hasbit) s8.push_back(bit);
    if (hascond) s9.push_back(cond);
  };
  const u32 newBit = K.nb;   // one new classical bit, written by HMR and consumed immediately
  u64 nNew = 0, nCx = 0, nIns = 0;
  auto emitAt = [&](u64 i) {
    auto h = hmrMap.find(i);
    if (h != hmrMap.end()) for (int j : h->second) {
      const Cand& c = C[j];
      u32 qs[3] = {(u32)c.spare, 0, 0}; emit((u8)(OP_HMR | 64), qs, true, newBit, false, 0); map.push_back((1ULL << 40) + nNew++);
      u32 qz[3] = {c.a, c.b, 0}; emit((u8)(OP_CZ | 128), qz, false, 0, true, newBit);
    }
    auto s = insMap.find(i);
    if (s != insMap.end()) for (int j : s->second) { const Cand& c = C[j]; u32 qq[3] = {c.a, c.b, (u32)c.spare}; emit((u8)OP_CCX, qq, false, 0, false, 0); nIns++; }
  };
  {
    KDec d(K); KOp o;
    while (d.next(o)) {
      const u64 i = d.i - 1;
      emitAt(i);
      auto it = opUsed.find(i);
      if (it != opUsed.end()) {
        const Cand& c = C[it->second];
        u32 qq[3] = {(u32)c.spare, o.q[2], 0};
        emit((u8)(OP_CX | (o.op & 128)), qq, false, 0, o.hascond, o.cond); nCx++;
        continue;
      }
      emit(o.op, o.q, o.hasbit, o.bit, o.hascond, o.cond);
      if (o.base == OP_HMR) map.push_back(i);
    }
    emitAt(K.nops);
  }
  FILE* f = fopen(argv[4], "wb");
  u8 head[104]; memcpy(head, K.d.data(), 104);
  u32 h4[4]; memcpy(h4, head + 16, 16); h4[2] = K.nb + 1; memcpy(head + 16, h4, 16);
  u64 h9[9]; memcpy(h9, head + 32, 72);
  h9[0] = s1.size(); h9[1] = s2.size(); h9[2] = s5.size(); h9[3] = s7.size(); h9[4] = s8.size(); h9[5] = s9.size();
  memcpy(head + 32, h9, 72);
  fwrite(head, 1, 104, f);
  size_t pos = 104; std::vector<std::pair<size_t, size_t>> tail;
  while (pos + 16 <= K.d.size()) {
    u64 ih[2]; memcpy(ih, &K.d[pos], 16);
    if (ih[0] == 0) fwrite(&K.d[pos], 1, 16 + ih[1], f);
    else if (ih[0] >= 10) tail.push_back({pos, 16 + ih[1]});
    pos += 16 + ih[1];
  }
  auto sec = [&](u64 idx, const void* p, size_t bytes) { u64 ih[2] = {idx, bytes}; fwrite(ih, 8, 2, f); if (bytes) fwrite(p, 1, bytes, f); };
  sec(1, s1.data(), s1.size()); sec(2, s2.data(), 4 * s2.size()); sec(3, s3.data(), 4 * s3.size()); sec(4, s4.data(), 4 * s4.size());
  sec(5, s5.data(), 4 * s5.size()); sec(6, s6.data(), 4 * s6.size()); sec(7, s7.data(), 4 * s7.size()); sec(8, s8.data(), 4 * s8.size());
  sec(9, s9.data(), 4 * s9.size());
  for (auto& t : tail) fwrite(&K.d[t.first], 1, t.second, f);
  fclose(f);
  FILE* fm = fopen(argv[5], "wb"); fwrite(map.data(), 8, map.size(), fm); fclose(fm);
  printf("ops %" PRIu64 " -> %zu; Toffolis turned into CX %" PRIu64 ", compute-once Toffolis added %" PRIu64 ", new HMR %" PRIu64 "\n", K.nops, s1.size(), nCx, nIns, nNew);
  return 0;
}
