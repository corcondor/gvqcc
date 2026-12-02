// dupmerge (own tool, w_push34): remove duplicate Toffolis found by dupmine.
// Pair (rep, dup): same layer, same condition scope, identical control forms and constants => identical products.
//  * different targets: the dup Toffoli is deleted and the rep Toffoli is conjugated by CX(t_rep -> t_dup) before and after
//    (the pair adds exactly the product to t_dup); needs t_dup not read / not reset / not swapped between rep and dup,
//    t_dup not a control of rep, and the classical condition bits not rewritten between rep and dup.
//  * same target (bucket of exactly one dup): both Toffolis cancel; needs the target untouched between them.
// usage: dupmerge in.kmb pairs.tsv out.kmb hmrmap.bin [maxMerges]
#include "kmbm.h"
#include <cinttypes>
#include <unordered_map>
#include <unordered_set>
#include <map>
#include <sstream>

struct Pair { u64 rep, dup; u32 rx, ry, rt, dx, dy, dt; int rka, rkb, dka, dkb, samet; std::vector<u32> cbR, cbD; bool bad = false, take = false; };

static std::vector<u32> parseList(const std::string& s) { std::vector<u32> v; std::stringstream ss(s); std::string t; while (std::getline(ss, t, ',')) { if (!t.empty()) v.push_back((u32)strtoul(t.c_str(), 0, 10)); } return v; }

int main(int argc, char** argv) {
  if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
  Kmb K; K.load(argv[1]);
  const size_t maxMerges = argc > 5 ? strtoull(argv[5], 0, 10) : (size_t)-1;
  std::vector<Pair> P;
  { FILE* f = fopen(argv[2], "r"); char line[8192];
    while (fgets(line, sizeof line, f)) {
      if (line[0] != 'P') continue;
      std::string s(line); std::vector<std::string> parts; { size_t a = 0; for (;;) { size_t b = s.find('|', a); parts.push_back(s.substr(a, b == std::string::npos ? std::string::npos : b - a)); if (b == std::string::npos) break; a = b + 1; } }
      if (parts.size() < 6) continue;
      Pair p; unsigned long long layer, sig, rep, dup; char c0;
      if (sscanf(parts[0].c_str(), " %c %llu %llu %llu %llu", &c0, &layer, &sig, &rep, &dup) != 5) continue;
      p.rep = rep; p.dup = dup;
      if (sscanf(parts[1].c_str(), "%u %u %u %d %d", &p.rx, &p.ry, &p.rt, &p.rka, &p.rkb) != 5) continue;
      if (sscanf(parts[2].c_str(), "%u %u %u %d %d", &p.dx, &p.dy, &p.dt, &p.dka, &p.dkb) != 5) continue;
      p.samet = atoi(parts[3].c_str());
      { std::string a = parts[4], b = parts[5]; auto trim = [](std::string& x) { while (!x.empty() && (x.back() == '\n' || x.back() == ' ')) x.pop_back(); while (!x.empty() && x[0] == ' ') x.erase(0, 1); }; trim(a); trim(b); p.cbR = parseList(a); p.cbD = parseList(b); }
      P.push_back(p);
    }
    fclose(f); }
  printf("pairs read %zu\n", P.size());
  // bucket sizes per rep (only same-target pairs with exactly one dup for that rep are used)
  std::unordered_map<u64, int> dupsOfRep, sameOfRep;
  for (auto& p : P) { dupsOfRep[p.rep]++; if (p.samet) sameOfRep[p.rep]++; }
  size_t nSkipStatic = 0;
  for (auto& p : P) {
    if (p.dka != p.rka || p.dkb != p.rkb) { p.bad = true; nSkipStatic++; continue; }
    if (p.cbR != p.cbD) { p.bad = true; nSkipStatic++; continue; }
    if (p.samet) { if (dupsOfRep[p.rep] != 1) { p.bad = true; nSkipStatic++; continue; } }
    else { if (p.dt == p.rx || p.dt == p.ry) { p.bad = true; nSkipStatic++; continue; } }
  }
  // pass 1: monitors
  const u32 NQ = K.nq;
  std::vector<std::vector<int>> byWire(NQ); std::unordered_map<u32, std::vector<int>> byBit;
  for (size_t i = 0; i < P.size(); i++) if (!P[i].bad) {
    byWire[P[i].samet ? P[i].rt : P[i].dt].push_back((int)i);
    for (u32 c : P[i].cbR) byBit[c & 0x7fffffffu].push_back((int)i);
  }
  { KDec d(K); KOp o; std::vector<u32> cond;
    while (d.next(o)) {
      const u64 i = d.i - 1;
      // wire roles: forbidden touches
      auto touch = [&](u32 w, bool forbidden) { if (!forbidden) return; for (int c : byWire[w]) if (P[c].rep < i && i < P[c].dup) P[c].bad = true; };
      switch (o.base) {
        case OP_Z: touch(o.q[0], true); break;
        case OP_R: case OP_HMR: touch(o.q[0], true); break;
        case OP_CX: touch(o.q[0], true); break;
        case OP_CZ: touch(o.q[0], true); touch(o.q[1], true); break;
        case OP_SWAP: touch(o.q[0], true); touch(o.q[1], true); break;
        case OP_CCX: touch(o.q[0], true); touch(o.q[1], true); break;
        case OP_CCZ: touch(o.q[0], true); touch(o.q[1], true); touch(o.q[2], true); break;
        case OP_CSWAP: touch(o.q[0], true); touch(o.q[1], true); touch(o.q[2], true); break;
        default: break;
      }
      if (o.base == OP_HMR || o.base == OP_BS0 || o.base == OP_BS1 || o.base == OP_BINV) {
        auto it = byBit.find(o.bit); if (it != byBit.end()) for (int c : it->second) if (P[c].rep < i && i < P[c].dup) P[c].bad = true;
      }
    } }
  // choose pairs
  std::unordered_set<u64> delOps; std::unordered_map<u64, std::vector<u32>> conj;  // rep op -> list of (t_rep, t_dup) flattened
  std::unordered_set<u64> usedDup;
  size_t nTake = 0, nSame = 0, nDiff = 0, nBad = 0;
  for (auto& p : P) {
    if (p.bad) { nBad++; continue; }
    if (nTake >= maxMerges) break;
    if (usedDup.count(p.dup) || delOps.count(p.rep) || delOps.count(p.dup)) continue;
    if (p.samet) { delOps.insert(p.rep); delOps.insert(p.dup); p.take = true; nSame++; nTake += 2; }
    else { delOps.insert(p.dup); auto& v = conj[p.rep]; v.push_back(p.rt); v.push_back(p.dt); p.take = true; nDiff++; nTake++; }
    usedDup.insert(p.dup);
  }
  printf("pairs ok after checks: static-skip %zu, monitor-reject %zu, merged different-target %zu, cancelled same-target pairs %zu => Toffolis removed %zu\n", nSkipStatic, nBad, nDiff, nSame, delOps.size());
  // pass 2: emit
  std::vector<u8> s1; std::vector<u32> s2, s3, s4, s5, s6, s7, s8, s9; std::vector<u64> map;
  s1.reserve(K.nops + 100000);
  auto emit = [&](u8 op, const u32* q, bool hasbit, u32 bit, bool hascond, u32 cond) {
    s1.push_back(op);
    const int cat = (op >> 4) & 3;
    if (cat == 3) { s2.push_back(q[0]); s3.push_back(q[1]); s4.push_back(q[2]); }
    else if (cat == 2) { s5.push_back(q[0]); s6.push_back(q[1]); }
    else if (cat == 1) s7.push_back(q[0]);
    if (hasbit) s8.push_back(bit);
    if (hascond) s9.push_back(cond);
  };
  size_t nAddedCx = 0;
  { KDec d(K); KOp o;
    while (d.next(o)) {
      const u64 i = d.i - 1;
      auto itc = conj.find(i);
      if (itc != conj.end()) { for (size_t k = 0; k + 1 < itc->second.size(); k += 2) { u32 q[3] = {itc->second[k], itc->second[k + 1], 0}; emit((u8)OP_CX, q, false, 0, false, 0); nAddedCx++; } }
      if (!delOps.count(i)) { emit(o.op, o.q, o.hasbit, o.bit, o.hascond, o.cond); if (o.base == OP_HMR) map.push_back(i); }
      else if (o.base == OP_HMR) { fprintf(stderr, "deleting an HMR?\n"); return 3; }
      if (itc != conj.end()) { for (size_t k = 0; k + 1 < itc->second.size(); k += 2) { u32 q[3] = {itc->second[k], itc->second[k + 1], 0}; emit((u8)OP_CX, q, false, 0, false, 0); nAddedCx++; } }
    } }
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
  printf("ops %" PRIu64 " -> %zu (removed %zu Toffoli ops, added %zu CX), child hmr %zu\n", K.nops, s1.size(), delOps.size(), nAddedCx, map.size());
  return 0;
}
