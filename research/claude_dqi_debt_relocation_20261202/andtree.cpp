// andtree (own tool, w_push34): census of AND trees (a Toffoli whose target starts at zero is an AND node).  How many
// Toffolis sit in wide zero tests that a random Toeplitz sketch could shrink?  Static pass, no simulation.
// usage: andtree in.kmb
#include "kmbm.h"
#include <cinttypes>
#include <map>
#include <algorithm>

int main(int argc, char** argv) {
  if (argc < 2) return 1;
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq;
  std::vector<u8> isS(NQ, 0);
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) isS[id & 0x7fffffffu] = 1;
  std::vector<u32> sz(NQ, 1);       // number of literal leaves of the AND tree held by the wire (1 = not an AND output)
  std::vector<u8> zero(NQ, 0);      // wire known to be zero
  for (u32 w = 0; w < NQ; w++) zero[w] = !isS[w];
  std::map<u32, u64> rootHist;      // root size -> number of such trees consumed
  u64 ccxFresh = 0, ccxOther = 0, ccz = 0, tofTotal = 0;
  std::map<u32, u64> nodeHist;      // node size bucket -> count
  KDec d(K); KOp o;
  auto consume = [&](u32 w) { if (sz[w] > 1) { rootHist[sz[w]]++; } };
  while (d.next(o)) {
    switch (o.base) {
      case OP_CCX: {
        tofTotal++;
        const u32 a = o.q[0], b = o.q[1], t = o.q[2];
        if (zero[t]) { ccxFresh++; sz[t] = sz[a] + sz[b]; zero[t] = 0; nodeHist[sz[t]]++; }
        else { ccxOther++; sz[t] = 1; }
      } break;
      case OP_CCZ: tofTotal++; ccz++; consume(o.q[0]); consume(o.q[1]); consume(o.q[2]); break;
      case OP_CSWAP: tofTotal++; sz[o.q[1]] = sz[o.q[2]] = 1; zero[o.q[1]] = zero[o.q[2]] = 0; break;
      case OP_CX: { const u32 a = o.q[0], t = o.q[1]; if (zero[t]) { sz[t] = sz[a]; zero[t] = 0; } else { sz[t] = 1; } } break;
      case OP_X: break;
      case OP_SWAP: std::swap(sz[o.q[0]], sz[o.q[1]]); { const u8 z = zero[o.q[0]]; zero[o.q[0]] = zero[o.q[1]]; zero[o.q[1]] = z; } break;
      case OP_Z: consume(o.q[0]); break;
      case OP_CZ: consume(o.q[0]); consume(o.q[1]); break;
      case OP_R: sz[o.q[0]] = 1; zero[o.q[0]] = 1; break;
      case OP_HMR: consume(o.q[0]); sz[o.q[0]] = 1; zero[o.q[0]] = 1; break;
      default: break;
    }
  }
  printf("toffoli-like %" PRIu64 " (CCX into a fresh zero wire = AND node: %" PRIu64 "; CCX accumulating into a live wire: %" PRIu64 "; CCZ %" PRIu64 ")\n", tofTotal, ccxFresh, ccxOther, ccz);
  printf("AND trees by root size (leaves): number of trees, toffolis (leaves-1)\n");
  const u32 edges[] = {2, 3, 5, 9, 17, 33, 49, 65, 129, 100000};
  for (size_t e = 0; e + 1 < sizeof(edges) / sizeof(edges[0]); e++) {
    u64 n = 0, t = 0; for (auto& kv : rootHist) if (kv.first >= edges[e] && kv.first < edges[e + 1]) { n += kv.second; t += kv.second * (kv.first - 1); }
    printf("  size %3u..%-6u : %8" PRIu64 " trees, %9" PRIu64 " toffolis\n", edges[e], edges[e + 1] - 1, n, t);
  }
  u64 wideT = 0, wideN = 0; for (auto& kv : rootHist) if (kv.first >= 40) { wideN += kv.second; wideT += kv.second * (kv.first - 1); }
  printf("wide trees (>= 40 leaves, where a 56-bit sketch can help): %" PRIu64 " trees holding about %" PRIu64 " toffolis\n", wideN, wideT);
  std::vector<std::pair<u32, u64>> big; for (auto& kv : rootHist) if (kv.first >= 24) big.push_back(kv);
  std::sort(big.rbegin(), big.rend());
  printf("largest roots (size:count):"); for (size_t k = 0; k < big.size() && k < 25; k++) printf(" %u:%" PRIu64, big[k].first, big[k].second); printf("\n");
  return 0;
}
