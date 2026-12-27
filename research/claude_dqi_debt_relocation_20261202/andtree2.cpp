// andtree2 (own tool, w_push34): census of AND trees (a Toffoli whose target starts at zero is an AND node) and
// classification of the 20..32-leaf ones.  Static pass, no simulation.   usage: andtree2 in.kmb
#include "kmbm.h"
#include <cinttypes>
#include <map>
#include <set>
#include <algorithm>

struct Big { u64 op; u32 sz; u32 lo, hi; int use; std::vector<u32> leaf; };

int main(int argc, char** argv) {
  if (argc < 2) return 1;
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq;
  std::vector<u8> isS(NQ, 0);
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) isS[id & 0x7fffffffu] = 1;
  std::vector<u32> sz(NQ, 1);
  std::vector<u8> zero(NQ, 0);
  for (u32 w = 0; w < NQ; w++) zero[w] = !isS[w];
  std::vector<std::vector<u32>> leaves(NQ);
  std::vector<Big> bigs; u64 opn = 0;
  std::map<u32, u64> rootHist;
  KDec d(K); KOp o;
  auto consume = [&](u32 w, int use) {
    if (sz[w] > 1) {
      rootHist[sz[w]]++;
      if (sz[w] >= 20 && sz[w] <= 32 && !leaves[w].empty()) {
        Big b; b.op = opn; b.sz = sz[w]; b.lo = *std::min_element(leaves[w].begin(), leaves[w].end()); b.hi = *std::max_element(leaves[w].begin(), leaves[w].end()); b.use = use; b.leaf = leaves[w]; bigs.push_back(b);
      }
    }
  };
  while (d.next(o)) {
    opn = d.i - 1;
    switch (o.base) {
      case OP_CCX: {
        const u32 a = o.q[0], b = o.q[1], t = o.q[2];
        if (zero[t]) {
          std::vector<u32> L;
          if (sz[a] > 1 && !leaves[a].empty()) L = leaves[a]; else L.push_back(a);
          if (sz[b] > 1 && !leaves[b].empty()) L.insert(L.end(), leaves[b].begin(), leaves[b].end()); else L.push_back(b);
          sz[t] = sz[a] + sz[b]; zero[t] = 0;
          if (sz[t] <= 40) leaves[t] = L; else leaves[t].clear();
        } else { sz[t] = 1; leaves[t].clear(); }
      } break;
      case OP_CCZ: consume(o.q[0], 3); consume(o.q[1], 3); consume(o.q[2], 3); break;
      case OP_CSWAP: sz[o.q[1]] = sz[o.q[2]] = 1; zero[o.q[1]] = zero[o.q[2]] = 0; leaves[o.q[1]].clear(); leaves[o.q[2]].clear(); break;
      case OP_CX: { const u32 a = o.q[0], t = o.q[1]; if (zero[t]) { sz[t] = sz[a]; leaves[t] = leaves[a]; zero[t] = 0; } else { sz[t] = 1; leaves[t].clear(); } } break;
      case OP_SWAP: std::swap(sz[o.q[0]], sz[o.q[1]]); std::swap(leaves[o.q[0]], leaves[o.q[1]]); { const u8 z = zero[o.q[0]]; zero[o.q[0]] = zero[o.q[1]]; zero[o.q[1]] = z; } break;
      case OP_Z: consume(o.q[0], 1); break;
      case OP_CZ: consume(o.q[0], 2); consume(o.q[1], 2); break;
      case OP_R: sz[o.q[0]] = 1; zero[o.q[0]] = 1; leaves[o.q[0]].clear(); break;
      case OP_HMR: consume(o.q[0], 0); sz[o.q[0]] = 1; zero[o.q[0]] = 1; leaves[o.q[0]].clear(); break;
      default: break;
    }
  }
  printf("trees with 20..32 leaves consumed: %zu\n", bigs.size());
  std::map<int, u64> byUse; for (auto& b : bigs) byUse[b.use]++;
  printf("  consumed by: measurement %" PRIu64 ", Z %" PRIu64 ", CZ %" PRIu64 ", CCZ %" PRIu64 "\n", byUse[0], byUse[1], byUse[2], byUse[3]);
  std::map<u64, u64> clus; for (auto& b : bigs) clus[b.op / 5000000]++;
  printf("  by 5M-op range:"); for (auto& kv : clus) printf(" %" PRIu64 "M:%" PRIu64, kv.first * 5, kv.second); printf("\n");
  std::map<u32, u64> bySize; for (auto& b : bigs) bySize[b.sz]++;
  printf("  by size:"); for (auto& kv : bySize) printf(" %u:%" PRIu64, kv.first, kv.second); printf("\n");
  size_t disjoint = 0, same = 0, partial = 0;
  for (size_t k = 1; k < bigs.size(); k++) {
    std::set<u32> A(bigs[k - 1].leaf.begin(), bigs[k - 1].leaf.end()); size_t c = 0; for (u32 x : bigs[k].leaf) c += A.count(x);
    if (c == 0) disjoint++; else if (c == bigs[k].leaf.size()) same++; else partial++;
  }
  printf("  consecutive trees: disjoint leaves %zu, identical leaves %zu, partly shared %zu\n", disjoint, same, partial);
  for (size_t k = 0; k < bigs.size() && k < 16; k++) {
    printf("   op %" PRIu64 " size %u wires %u..%u use %d leaves:", bigs[k].op, bigs[k].sz, bigs[k].lo, bigs[k].hi, bigs[k].use);
    for (size_t t = 0; t < bigs[k].leaf.size() && t < 8; t++) printf(" %u", bigs[k].leaf[t]);
    printf("\n");
  }
  return 0;
}
