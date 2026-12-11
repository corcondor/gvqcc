// cczscan (own tool, w_push34): structure of the CCZ phase gates.
// Operand identity = (wire, version); version changes whenever the wire's value can change.  Two CCZ that share two
// operands under the same condition can be merged: CCZ(a,b,c)CCZ(a,b,d) = CCZ(a,b,c^d) with CX(d,c) around it.
// Also reports how many CCZ have an operand pair already ANDed into a wire (CCX into a zero wire) that is still unchanged.
// usage: cczscan circuit.kmb out.tsv
#include "kmbm.h"
#include <algorithm>
#include <cinttypes>
#include <set>
#include <unordered_map>

struct Z { u64 op; u32 w[3]; u64 v[3]; u64 sig; u8 cond; };

int main(int argc, char** argv) {
  if (argc < 3) { fprintf(stderr, "usage\n"); return 1; }
  Kmb K; K.load(argv[1]);
  std::vector<u64> ver(K.nq, 0), bitver(K.nb + 16, 0);
  std::vector<Z> zs;
  std::vector<u64> sigstk(1, 1);
  u64 nextv = 1;
  // AND nodes: key (min(ka), max(kb)) of control (wire,version) -> (target wire, target version)
  auto key = [&](u32 w) { return ((u64)w << 40) | ver[w]; };
  std::unordered_map<u64, std::pair<u32, u64>> andNode;
  auto pk = [](u64 a, u64 b) { if (a > b) std::swap(a, b); return a * 0x9E3779B97F4A7C15ULL ^ (b + 0x632BE59BD9B4E019ULL); };
  std::vector<u8> isZeroWire(K.nq, 1);
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) isZeroWire[id & 0x7fffffffu] = 0;
  u64 nAndAvail = 0;
  KDec d(K); KOp o;
  while (d.next(o)) {
    const u64 i = d.i - 1;
    if (o.base == OP_POP) { if (o.op & 128) sigstk.push_back(sigstk.back() * 0x100000001B3ULL ^ ((u64)o.cond << 20) ^ bitver[o.cond & 0x7fffffffu]); else if (sigstk.size() > 1) sigstk.pop_back(); continue; }
    const u64 sig = sigstk.back() * 31 + (o.hascond ? ((u64)o.cond + 1) * 0x2545F4914F6CDD1DULL ^ bitver[o.cond & 0x7fffffffu] : 0);
    const bool plain = !o.hascond && sigstk.size() == 1;
    auto bump = [&](u32 w) { ver[w] = nextv++; };
    switch (o.base) {
      case OP_CCZ: {
        Z z{}; z.op = i; z.sig = sig; z.cond = !plain;
        for (int k = 0; k < 3; k++) { z.w[k] = o.q[k]; z.v[k] = key(o.q[k]); }
        for (int k = 0; k < 3; k++) { auto it = andNode.find(pk(z.v[k], z.v[(k + 1) % 3])); if (it != andNode.end() && key(it->second.first) == it->second.second) { nAndAvail++; break; } }
        zs.push_back(z); } break;
      case OP_CCX: {
        const u64 ka = key(o.q[0]), kb = key(o.q[1]); const u32 t = o.q[2];
        const bool fresh = isZeroWire[t] && plain;
        bump(t); isZeroWire[t] = 0;
        if (fresh) andNode[pk(ka, kb)] = {t, key(t)};
      } break;
      case OP_CSWAP: bump(o.q[1]); bump(o.q[2]); isZeroWire[o.q[1]] = isZeroWire[o.q[2]] = 0; break;
      case OP_CX: bump(o.q[1]); isZeroWire[o.q[1]] = 0; break;
      case OP_X: bump(o.q[0]); isZeroWire[o.q[0]] = 0; break;
      case OP_SWAP:
        if (plain) { std::swap(ver[o.q[0]], ver[o.q[1]]); std::swap(isZeroWire[o.q[0]], isZeroWire[o.q[1]]); }
        else { bump(o.q[0]); bump(o.q[1]); }
        break;
      case OP_R: case OP_HMR: bump(o.q[0]); if (plain) isZeroWire[o.q[0]] = 1; if (o.base == OP_HMR) bitver[o.bit]++; break;
      case OP_BS0: case OP_BS1: case OP_BINV: bitver[o.bit]++; break;
      default: break;
    }
  }
  printf("CCZ %zu (conditional %zu), with some operand pair available as a fresh AND wire %" PRIu64 "\n", zs.size(),
         (size_t)std::count_if(zs.begin(), zs.end(), [](const Z& z) { return z.cond; }), nAndAvail);
  // shared pairs (keys include versions, so equal keys mean equal values)
  std::unordered_map<u64, std::vector<u32>> byPair;
  for (u32 j = 0; j < zs.size(); j++) { const Z& z = zs[j]; for (int k = 0; k < 3; k++) byPair[pk(z.v[k], z.v[(k + 1) % 3])].push_back(j); }
  std::vector<std::pair<size_t, u64>> groups;
  for (auto& kv : byPair) if (kv.second.size() > 1) groups.push_back({kv.second.size(), kv.first});
  std::sort(groups.rbegin(), groups.rend());
  std::vector<u8> taken(zs.size(), 0);
  size_t saveSame = 0, saveAny = 0; std::set<size_t> hist;
  for (auto& g : groups) {
    std::unordered_map<u64, int> bySig; int n = 0;
    for (u32 j : byPair[g.second]) if (!taken[j]) { bySig[zs[j].sig]++; n++; }
    if (n < 2) continue;
    for (u32 j : byPair[g.second]) taken[j] = 1;
    saveAny += n - 1; for (auto& kv : bySig) saveSame += kv.second - 1;
  }
  printf("pair groups with >=2 CCZ: %zu; greedy merge saves (any condition) %zu static CCZ, (same condition) %zu\n", groups.size(), saveAny, saveSame);
  // operand overlap by position
  size_t nTwoNear = 0;
  for (u32 j = 1; j < zs.size(); j++) { int c = 0; for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) c += zs[j].v[a] == zs[j - 1].v[b]; if (c >= 2) nTwoNear++; }
  printf("consecutive CCZ sharing two operands: %zu\n", nTwoNear);
  FILE* f = fopen(argv[2], "w");
  for (const Z& z : zs) fprintf(f, "%" PRIu64 " %u %u %u %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %d\n", z.op, z.w[0], z.w[1], z.w[2], z.v[0] & 0xffffffffffULL, z.v[1] & 0xffffffffffULL, z.v[2] & 0xffffffffffULL, z.sig, z.cond);
  fclose(f);
  return 0;
}
