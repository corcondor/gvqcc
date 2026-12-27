// patch (own tool, w_push34): remove every operation conditioned on one measurement outcome and pay its phase with
// free Z gates later.  usage: patch in.kmb out.kmb hmrmap.bin "<hmr_op> <insert_op> <const> <n> q1 .. qn" ...
// The measured value v at hmr_op equals const XOR q1 XOR .. XOR qn just before insert_op (checked separately).
// The measurement writes a fresh classical bit; the corrections are conditioned on it.  hmrmap.bin lists, for every
// HMR of the child in order, the op index of the same HMR in the parent (to replay identical outcomes in both).
#include "kmbm.h"
#include <cinttypes>

struct Rel { u64 h, at; int cst; std::vector<u32> w; std::vector<std::pair<u32, u32>> pr; u32 bit = 0, nbit = 0; bool active = false, done = false, inserted = false; u64 delOps = 0, delTof = 0; };

int main(int argc, char** argv) {
  if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
  Kmb K; K.load(argv[1]);
  std::vector<Rel> R;
  for (int a = 4; a < argc; a++) {
    Rel r; int n = 0, used = 0; const char* s = argv[a];
    if (sscanf(s, "%" SCNu64 " %" SCNu64 " %d %d%n", &r.h, &r.at, &r.cst, &n, &used) != 4) return 2;
    s += used; for (int i = 0; i < n; i++) { u32 q; int u = 0; if (sscanf(s, "%u%n", &q, &u) != 1) return 2; r.w.push_back(q); s += u; }
    { int np = 0, u = 0; if (sscanf(s, "%d%n", &np, &u) == 1) { s += u; for (int i = 0; i < np; i++) { u32 x, y; int u2 = 0; if (sscanf(s, "%u %u%n", &x, &y, &u2) != 2) return 2; r.pr.push_back({x, y}); s += u2; } } }
    R.push_back(r);
  }
  const u32 NB = K.nb;
  for (size_t k = 0; k < R.size(); k++) R[k].nbit = NB + (u32)k;
  std::vector<u8> s1; std::vector<u32> s2, s3, s4, s5, s6, s7, s8, s9; std::vector<u64> map;
  s1.reserve(K.nops + 1000);
  auto emit = [&](u8 op, const u32* q, bool hasbit, u32 bit, bool hascond, u32 cond) {
    s1.push_back(op);
    const int cat = (op >> 4) & 3;
    if (cat == 3) { s2.push_back(q[0]); s3.push_back(q[1]); s4.push_back(q[2]); }
    else if (cat == 2) { s5.push_back(q[0]); s6.push_back(q[1]); }
    else if (cat == 1) s7.push_back(q[0]);
    if (hasbit) s8.push_back(bit);
    if (hascond) s9.push_back(cond);
  };
  std::vector<u8> st;  // 1 = this condition scope is removed
  KDec d(K); KOp o;
  while (d.next(o)) {
    const u64 i = d.i - 1;
    const bool delScope = !st.empty() && st.back();
    for (auto& r : R) if (!r.inserted && i == r.at) {
      if (!st.empty()) { fprintf(stderr, "insert point %" PRIu64 " is inside a condition scope\n", i); return 3; }
      if (!r.done) { fprintf(stderr, "insert point before the measurement\n"); return 3; }
      if (r.cst) emit((u8)(OP_NEG | 128), nullptr, false, 0, true, r.nbit);
      for (u32 w : r.w) { u32 q[3] = {w, 0, 0}; emit((u8)(OP_Z | 128), q, false, 0, true, r.nbit); }
      for (auto& p : r.pr) { u32 q[3] = {p.first, p.second, 0}; emit((u8)(OP_CZ | 128), q, false, 0, true, r.nbit); }
      r.inserted = true;
    }
    auto onBit = [&](u32 cond) -> Rel* {
      for (auto& r : R) if (r.active && (cond & 0x7fffffffu) == r.bit) {
        if (cond >> 31) { fprintf(stderr, "negated use of a removed outcome at %" PRIu64 "\n", i); exit(3); }
        return &r;
      }
      return nullptr;
    };
    if (o.base == OP_POP) {
      if (o.op & 128) {
        Rel* r = onBit(o.cond); const bool del = delScope || r;
        st.push_back(del); if (!del) emit(o.op, o.q, o.hasbit, o.bit, o.hascond, o.cond);
      } else {
        if (st.empty()) { fprintf(stderr, "stack underflow\n"); return 3; }
        const bool del = st.back(); st.pop_back(); if (!del) emit(o.op, o.q, o.hasbit, o.bit, o.hascond, o.cond);
      }
      continue;
    }
    Rel* r = o.hascond ? onBit(o.cond) : nullptr;
    bool del = delScope || r;
    const bool writes = o.base == OP_HMR || o.base == OP_BS0 || o.base == OP_BS1 || o.base == OP_BINV;
    if (del) {
      const bool tof = o.base == OP_CCX || o.base == OP_CCZ || o.base == OP_CSWAP;
      Rel* who = r; if (!who) for (auto& x : R) if (x.active) { who = &x; }
      if (who) { who->delOps++; if (tof) who->delTof++; }
      if (writes) for (auto& x : R) if (x.active && o.bit == x.bit) { fprintf(stderr, "removed op %" PRIu64 " writes a removed outcome bit\n", i); return 3; }
      continue;
    }
    if (writes) for (auto& x : R) if (x.active && o.bit == x.bit) x.active = false;
    bool isTarget = false;
    for (auto& x : R) if (i == x.h) {
      if (o.base != OP_HMR || delScope) { fprintf(stderr, "op %" PRIu64 " is not a plain HMR\n", i); return 3; }
      x.bit = o.bit; x.active = true; x.done = true; isTarget = true;
      emit(o.op, o.q, true, x.nbit, o.hascond, o.cond); map.push_back(i);
    }
    if (isTarget) continue;
    emit(o.op, o.q, o.hasbit, o.bit, o.hascond, o.cond);
    if (o.base == OP_HMR) map.push_back(i);
  }
  for (auto& r : R) {
    if (!r.inserted || !r.done) { fprintf(stderr, "relocation at %" PRIu64 " not applied\n", r.h); return 3; }
    printf("relocated hmr %" PRIu64 " bit %u -> %u: removed %" PRIu64 " ops, %" PRIu64 " static toffolis; %zu free gates at %" PRIu64 "\n",
           r.h, r.bit, r.nbit, r.delOps, r.delTof, r.w.size() + r.cst, r.at);
  }
  FILE* f = fopen(argv[2], "wb");
  u8 head[104]; memcpy(head, K.d.data(), 104);
  const u32 nbNew = NB + (u32)R.size(); memcpy(head + 24, &nbNew, 4);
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
  FILE* fm = fopen(argv[3], "wb"); fwrite(map.data(), 8, map.size(), fm); fclose(fm);
  printf("ops %" PRIu64 " -> %zu, child hmr %zu\n", K.nops, s1.size(), map.size());
  return 0;
}
