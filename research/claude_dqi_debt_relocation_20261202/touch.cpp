// touch (own tool, w_push34): the life of a wire before its measurement: writes (targets of CX/CCX/...), reads (controls,
// phase operands), Toffolis that write it, and the Toffoli-like operations in between.
// usage: touch in.kmb window h1 q1 [h2 q2 ...]
#include "kmbm.h"
#include <cinttypes>
#include <algorithm>

int main(int argc, char** argv) {
  if (argc < 5) return 1;
  Kmb K; K.load(argv[1]);
  const u64 win = strtoull(argv[2], 0, 10);
  struct Tg { u64 h; u32 q; u64 firstW = 0, lastW = 0, lastR = 0, nW = 0, nR = 0, nTW = 0, nTR = 0; std::vector<std::string> ev; u64 firstTouch = 0; bool any = false; };
  std::vector<Tg> T; for (int a = 3; a + 1 < argc; a += 2) T.push_back({strtoull(argv[a], 0, 10), (u32)strtoul(argv[a + 1], 0, 10)});
  u64 maxh = 0; for (auto& t : T) maxh = std::max(maxh, t.h);
  KDec d(K); KOp o; std::vector<u64> tofPrefix;  // Toffoli-like count so far
  u64 tof = 0; std::vector<u64> tofAt(T.size(), 0);
  while (d.next(o)) {
    const u64 i = d.i - 1; if (i > maxh) break;
    const bool isTof = o.base == OP_CCX || o.base == OP_CCZ || o.base == OP_CSWAP;
    for (size_t k = 0; k < T.size(); k++) {
      Tg& t = T[k]; if (i >= t.h || i + win < t.h) continue;
      if (o.base == OP_POP) continue;
      bool wr = false, rd = false;
      switch (o.base) {
        case OP_X: wr = o.q[0] == t.q; break;
        case OP_R: wr = o.q[0] == t.q; break;
        case OP_HMR: wr = o.q[0] == t.q; break;
        case OP_CX: rd = o.q[0] == t.q; wr = o.q[1] == t.q; break;
        case OP_CCX: rd = o.q[0] == t.q || o.q[1] == t.q; wr = o.q[2] == t.q; break;
        case OP_SWAP: wr = o.q[0] == t.q || o.q[1] == t.q; break;
        case OP_CSWAP: rd = o.q[0] == t.q; wr = o.q[1] == t.q || o.q[2] == t.q; break;
        case OP_Z: rd = o.q[0] == t.q; break;
        case OP_CZ: rd = o.q[0] == t.q || o.q[1] == t.q; break;
        case OP_CCZ: rd = o.q[0] == t.q || o.q[1] == t.q || o.q[2] == t.q; break;
        default: break;
      }
      if (!wr && !rd) continue;
      if (!t.any) { t.any = true; t.firstTouch = i; }
      if (wr) { if (!t.nW) t.firstW = i; t.lastW = i; t.nW++; if (o.base == OP_CCX || o.base == OP_CSWAP) t.nTW++; }
      if (rd) { t.lastR = i; t.nR++; if (isTof) t.nTR++; }
      if (t.ev.size() < 60 || i + 40 > t.h) { char b[120]; snprintf(b, sizeof b, "%" PRIu64 " %s%s%s base %u q %u %u %u", i, wr ? "W" : "", rd ? "R" : "", o.hascond ? " cond" : "", o.base, o.q[0], o.q[1], o.q[2]); t.ev.push_back(b); }
    }
  }
  for (auto& t : T) {
    printf("wire q%u before measurement %" PRIu64 " (window %" PRIu64 "): first touch %" PRIu64 " (%" PRIu64 " before), writes %" PRIu64 " (toffoli writes %" PRIu64 ") first %" PRIu64 " last %" PRIu64 ", reads %" PRIu64 " (as toffoli control/phase %" PRIu64 ") last read %" PRIu64 " (%" PRIu64 " before)\n",
           t.q, t.h, win, t.firstTouch, t.h - t.firstTouch, t.nW, t.nTW, t.firstW, t.lastW, t.nR, t.nTR, t.lastR, t.lastR ? t.h - t.lastR : 0);
    for (size_t k = 0; k < t.ev.size() && k < 24; k++) printf("   %s\n", t.ev[k].c_str());
    if (t.ev.size() > 24) { printf("   ...\n"); for (size_t k = t.ev.size() - 10; k < t.ev.size(); k++) printf("   %s\n", t.ev[k].c_str()); }
  }
  return 0;
}
