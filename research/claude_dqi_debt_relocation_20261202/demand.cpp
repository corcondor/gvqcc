// demand (own tool, w_push34): AND nodes whose every use happens under a classical condition that the compute lacks.
// Such a compute (and its measurement fix-up) could take the same condition: executed cost drops by about half.
// A node = CCX into a statically zero wire, kept while the wire is only renamed (unconditional SWAP) or complemented.
// Uses: CZ/CCZ/Z operands (with their conditions), controls of another node (inherits that node's demand);
// any other read or write of the wire makes the node "always needed".  Literals must be stable since the compute.
// usage: demand circuit.kmb out.tsv
#include "kmbm.h"
#include <algorithm>
#include <cinttypes>
#include <iterator>

typedef std::vector<u64> Lits;  // sorted (bit << 32 | version << 1 | negated)
struct Use { Lits l; int owner; };  // owner >= 0: measurement fix-up of that node
struct Node { u64 op; Lits own; bool always = false, ended = false; std::vector<Use> uses; std::vector<std::pair<u32, Lits>> kids; };

static Lits unite(const Lits& a, const Lits& b) { Lits r; std::set_union(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r)); return r; }
static Lits inter(const Lits& a, const Lits& b) { Lits r; std::set_intersection(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r)); return r; }

int main(int argc, char** argv) {
  if (argc < 3) { fprintf(stderr, "usage\n"); return 1; }
  Kmb K; K.load(argv[1]);
  std::vector<u8> isZero(K.nq, 1);
  for (int i = 0; K.regs.count("S" + std::to_string(i)); i++) for (u32 id : K.regs["S" + std::to_string(i)]) isZero[id & 0x7fffffffu] = 0;
  std::vector<u32> bver(K.nb + 16, 0);
  std::vector<int> nodeOf(K.nq, -1), bitOwner(K.nb + 16, -1);
  std::vector<u32> bitOwnerVer(K.nb + 16, 0);
  std::vector<std::vector<u64>> mods(K.nb + 16);
  std::vector<Node> N;
  std::vector<Lits> stk(1);
  KDec d(K); KOp o; int depth = 0;
  auto lit = [&](u32 c) { const u32 b = c & 0x7fffffffu; return ((u64)b << 32) | ((u64)bver[b] << 1) | (c >> 31); };
  auto kill = [&](u32 w) { if (nodeOf[w] >= 0) { N[nodeOf[w]].always = true; } };
  auto drop = [&](u32 w) { nodeOf[w] = -1; };
  while (d.next(o)) {
    const u64 i = d.i - 1;
    if (o.base == OP_POP) {
      if (o.op & 128) { Lits l = stk.back(); l.insert(std::upper_bound(l.begin(), l.end(), lit(o.cond)), lit(o.cond)); stk.push_back(l); }
      else if (stk.size() > 1) stk.pop_back();
      continue;
    }
    Lits here = stk.back();
    if (o.hascond) here.insert(std::upper_bound(here.begin(), here.end(), lit(o.cond)), lit(o.cond));
    const bool plain = here.empty();
    auto use = [&](u32 w) {
      if (nodeOf[w] < 0) return;
      Use u{{}, -1};
      for (u64 l : here) { const u32 b = (u32)(l >> 32); if (u.owner < 0 && !(l & 1) && bitOwner[b] >= 0 && bitOwnerVer[b] == (u32)((l >> 1) & 0x7fffffffU)) u.owner = bitOwner[b]; else u.l.push_back(l); }
      N[nodeOf[w]].uses.push_back(u); };
    switch (o.base) {
      case OP_CCX: {
        const u32 t = o.q[2];
        const bool fresh = isZero[t];
        if (fresh) {
          const u32 id = (u32)N.size(); Node n; n.op = i; n.own = here;
          for (int k = 0; k < 2; k++) if (nodeOf[o.q[k]] >= 0) N[nodeOf[o.q[k]]].kids.push_back({id, here});
          N.push_back(n); nodeOf[t] = (int)id;
        } else { kill(o.q[0]); kill(o.q[1]); kill(t); drop(t); }
        isZero[t] = 0;
      } break;
      case OP_CCZ: use(o.q[0]); use(o.q[1]); use(o.q[2]); break;
      case OP_CZ: use(o.q[0]); use(o.q[1]); break;
      case OP_Z: use(o.q[0]); break;
      case OP_CSWAP: kill(o.q[0]); kill(o.q[1]); kill(o.q[2]); drop(o.q[1]); drop(o.q[2]); isZero[o.q[1]] = isZero[o.q[2]] = 0; break;
      case OP_CX: kill(o.q[0]); if (nodeOf[o.q[1]] >= 0) { kill(o.q[1]); drop(o.q[1]); } isZero[o.q[1]] = 0; break;
      case OP_X: if (nodeOf[o.q[0]] >= 0 && !plain) { kill(o.q[0]); } isZero[o.q[0]] = 0; break;
      case OP_SWAP:
        if (plain) { std::swap(nodeOf[o.q[0]], nodeOf[o.q[1]]); std::swap(isZero[o.q[0]], isZero[o.q[1]]); }
        else { kill(o.q[0]); kill(o.q[1]); drop(o.q[0]); drop(o.q[1]); isZero[o.q[0]] = isZero[o.q[1]] = 0; }
        break;
      case OP_R: case OP_HMR:
        if (nodeOf[o.q[0]] >= 0) { N[nodeOf[o.q[0]]].ended = true; if (o.base == OP_HMR) { bitOwner[o.bit] = nodeOf[o.q[0]]; bitOwnerVer[o.bit] = bver[o.bit] + 1; } }
        drop(o.q[0]); if (plain) isZero[o.q[0]] = 1;
        if (o.base == OP_HMR) { bver[o.bit]++; mods[o.bit].push_back(i); }
        break;
      case OP_BS0: case OP_BS1: case OP_BINV: bver[o.bit]++; mods[o.bit].push_back(i); break;
      default: break;
    }
  }
  for (u32 w = 0; w < K.nq; w++) kill(w);
  // demand: literals shared by all uses (a child inherits its own demand plus the literals where it consumed the parent)
  std::vector<Lits> need(N.size()); std::vector<u8> any(N.size(), 0);
  size_t nHoist = 0, nDead = 0; double gain = 0; std::vector<std::pair<u64, Lits>> out;
  for (size_t k = N.size(); k-- > 0;) {
    Node& n = N[k];
    if (n.always || !n.ended) continue;
    bool first = true; Lits common; bool bad = false;
    for (auto& u : n.uses) {
      Lits l = u.l;
      if (u.owner >= 0 && u.owner != (int)k) { if (!any[u.owner]) { } else l = unite(l, need[u.owner]); }
      common = first ? l : inter(common, l); first = false; }
    for (auto& kid : n.kids) {
      if (!any[kid.first]) { bad = true; break; }
      const Lits s = unite(need[kid.first], kid.second); common = first ? s : inter(common, s); first = false; }
    if (bad) continue;
    if (first) { nDead++; continue; }  // never used before measurement
    any[k] = 1;
    // keep only literals whose bit already had that value when the node was computed
    Lits avail; for (u64 l : common) { const u32 b = (u32)(l >> 32); const u32 v = (u32)((l >> 1) & 0x7fffffffU); const u32 vc = (u32)(std::lower_bound(mods[b].begin(), mods[b].end(), n.op) - mods[b].begin()); if (v == vc) avail.push_back(l); }
    need[k] = avail;
    Lits extra; std::set_difference(avail.begin(), avail.end(), n.own.begin(), n.own.end(), std::back_inserter(extra));
    // only literals whose bit value already existed at the compute (same version)
    if (!extra.empty()) { nHoist++; gain += (n.own.empty() ? 1.0 : 1.0 / (1 << std::min<size_t>(n.own.size(), 20))) * (1.0 - 1.0 / (1 << std::min<size_t>(extra.size(), 20))); out.push_back({n.op, extra}); }
  }
  printf("AND nodes %zu, ended %zu, never used %zu, hoistable %zu, rough executed saving %.1f\n", N.size(),
         (size_t)std::count_if(N.begin(), N.end(), [](const Node& n) { return n.ended; }), nDead, nHoist, gain);
  std::reverse(out.begin(), out.end());
  FILE* f = fopen(argv[2], "w");
  for (auto& p : out) { fprintf(f, "%" PRIu64, p.first); for (u64 l : p.second) fprintf(f, " %" PRIu64 ":%" PRIu64 "%s", l >> 32, (l >> 1) & 0x7fffffffULL, (l & 1) ? "n" : ""); fprintf(f, "\n"); }
  fclose(f);
  return 0;
}
