// deadscan (own tool, w_push34): Toffolis whose product is never read before the target is measured away.
// A contribution made by CCX g to qubit t stays "unread" while t is only XORed into (X, CX target, CCX target)
// or renamed by an unconditional SWAP.  Any read of t (control, CX source, CZ/Z/CCZ, CSWAP, conditional SWAP) marks it used.
// If HMR/R resets t first (or the circuit ends), the product only influenced a measurement phase.
// usage: deadscan circuit.kmb out.tsv
#include "kmbm.h"
#include <cinttypes>

int main(int argc, char** argv) {
  if (argc < 3) { fprintf(stderr, "usage\n"); return 1; }
  Kmb K; K.load(argv[1]);
  struct C { u64 op; u8 cond; };
  std::vector<std::vector<C>> pend(K.nq);
  std::vector<std::pair<u64, u64>> dead;  // (CCX op, HMR/R op)
  KDec d(K); KOp o; int depth = 0; u64 nccx = 0;
  auto used = [&](u32 q) { pend[q].clear(); };
  while (d.next(o)) {
    const u64 i = d.i - 1;
    if (o.base == OP_POP) { if (o.op & 128) depth++; else if (depth) depth--; continue; }
    const bool plain = !o.hascond && depth == 0;
    switch (o.base) {
      case OP_CCX: nccx++; used(o.q[0]); used(o.q[1]); pend[o.q[2]].push_back({i, (u8)!plain}); break;
      case OP_CCZ: used(o.q[0]); used(o.q[1]); used(o.q[2]); break;
      case OP_CSWAP: used(o.q[0]); used(o.q[1]); used(o.q[2]); break;
      case OP_CX: used(o.q[0]); break;
      case OP_CZ: used(o.q[0]); used(o.q[1]); break;
      case OP_Z: used(o.q[0]); break;
      case OP_SWAP: if (plain) pend[o.q[0]].swap(pend[o.q[1]]); else { used(o.q[0]); used(o.q[1]); } break;
      case OP_R: case OP_HMR:
        for (auto& c : pend[o.q[0]]) if (plain || !c.cond) dead.push_back({c.op, i});
        if (plain) pend[o.q[0]].clear();
        break;
      default: break;
    }
  }
  for (u32 q = 0; q < K.nq; q++) for (auto& c : pend[q]) dead.push_back({c.op, ~0ULL});
  printf("CCX %" PRIu64 ", never read before reset or end: %zu\n", nccx, dead.size());
  FILE* f = fopen(argv[2], "w");
  for (auto& p : dead) fprintf(f, "%" PRIu64 " %" PRId64 "\n", p.first, p.second == ~0ULL ? (long long)-1 : (long long)p.second);
  fclose(f);
  return 0;
}
