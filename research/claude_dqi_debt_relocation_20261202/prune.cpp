// prune (own tool, w_push34): rewrite listed paid gates that are constant or affine on valid inputs.
// list lines: "<op index> D"            delete the gate (CCX/CCZ with zero product, CSWAP that never acts)
//             "<op index> A"            CCX(a,b,t) -> CX(a,t)   (a implies b)
//             "<op index> B"            CCX(a,b,t) -> CX(b,t)   (b implies a)
//             "<op index> L w1 w2 ..."  CCX(a,b,t) -> CX(w1,t) CX(w2,t) ... (index nq = constant 1, i.e. X(t))
// The same classical condition is kept on every replacement.  usage: prune in.kmb list.txt out.kmb hmrmap.bin
#include "kmbm.h"
#include <cinttypes>
#include <unordered_map>

struct Act { char t; std::vector<u32> comb; };

int main(int argc, char** argv) {
  if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
  Kmb K; K.load(argv[1]);
  std::unordered_map<u64, Act> act;
  { FILE* f = fopen(argv[2], "r"); static char line[1 << 16];
    while (fgets(line, sizeof line, f)) { char* e = nullptr; const u64 i = strtoull(line, &e, 10); if (e == line) continue; while (*e == ' ') e++; Act a{*e, {}}; if (*e) e++;
      for (;;) { char* n = nullptr; const unsigned long v = strtoul(e, &n, 10); if (n == e) break; a.comb.push_back((u32)v); e = n; }
      if (act.count(i)) { fprintf(stderr, "duplicate entry %" PRIu64 "\n", i); return 3; }
      act[i] = a; }
    fclose(f); }
  std::vector<u8> s1; std::vector<u32> s2, s3, s4, s5, s6, s7, s8, s9; std::vector<u64> map;
  s1.reserve(K.nops);
  auto emit = [&](u8 op, const u32* q, bool hasbit, u32 bit, bool hascond, u32 cond) {
    s1.push_back(op);
    const int cat = (op >> 4) & 3;
    if (cat == 3) { s2.push_back(q[0]); s3.push_back(q[1]); s4.push_back(q[2]); }
    else if (cat == 2) { s5.push_back(q[0]); s6.push_back(q[1]); }
    else if (cat == 1) s7.push_back(q[0]);
    if (hasbit) s8.push_back(bit);
    if (hascond) s9.push_back(cond);
  };
  size_t nD = 0, nA = 0, nB = 0, nL = 0, nCX = 0, nX = 0, nSeen = 0;
  { KDec d(K); KOp o;
    while (d.next(o)) {
      const u64 i = d.i - 1;
      auto it = act.find(i);
      if (it == act.end()) { emit(o.op, o.q, o.hasbit, o.bit, o.hascond, o.cond); if (o.base == OP_HMR) map.push_back(i); continue; }
      nSeen++;
      const char c = it->second.t;
      if (c == 'D' && (o.base == OP_CCX || o.base == OP_CCZ || o.base == OP_CSWAP)) { nD++; continue; }
      if ((c == 'A' || c == 'B') && o.base == OP_CCX) {
        u32 q[3] = {c == 'A' ? o.q[0] : o.q[1], o.q[2], 0};
        emit((u8)(OP_CX | (o.op & 128)), q, false, 0, o.hascond, o.cond);
        (c == 'A' ? nA : nB)++;
        continue;
      }
      if (c == 'L' && o.base == OP_CCX) {
        for (u32 w : it->second.comb) {
          if (w < K.nq) {
            if (w == o.q[2]) { fprintf(stderr, "entry %" PRIu64 ": target inside the combination\n", i); return 3; }
            u32 q[3] = {w, o.q[2], 0};
            emit((u8)(OP_CX | (o.op & 128)), q, false, 0, o.hascond, o.cond); nCX++;
          } else {
            u32 q[3] = {o.q[2], 0, 0};
            emit((u8)(OP_X | (o.op & 128)), q, false, 0, o.hascond, o.cond); nX++;
          }
        }
        nL++;
        continue;
      }
      fprintf(stderr, "list entry %" PRIu64 " %c does not match op %u\n", i, c, o.base); return 3;
    } }
  if (nSeen != act.size()) { fprintf(stderr, "only %zu of %zu entries matched\n", nSeen, act.size()); return 3; }
  FILE* f = fopen(argv[3], "wb");
  u8 head[104]; memcpy(head, K.d.data(), 104);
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
  FILE* fm = fopen(argv[4], "wb"); fwrite(map.data(), 8, map.size(), fm); fclose(fm);
  printf("ops %" PRIu64 " -> %zu; deleted %zu, replaced by CX(a) %zu, by CX(b) %zu, by a combination %zu (CX %zu, X %zu); child hmr %zu\n",
         K.nops, s1.size(), nD, nA, nB, nL, nCX, nX, map.size());
  return 0;
}
