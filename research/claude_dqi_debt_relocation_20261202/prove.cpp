// prove (own tool, w_push34): for a relocation "value of wire q(h) at measurement h == const XOR wires at time t":
// (1) test it from RANDOM states W ops before h (all wires, bits, outcomes random), (2) write the backward cone of that
// window for a SAT proof.  usage: prove in.kmb outdir W1,W2,... "h t const n q1..qn" [more]
#include "kmbm.h"
#include <algorithm>
#include <set>
#include <map>
#include <cinttypes>

struct Prog { u8 op, base; u16 q0, q1, q2; u32 bit, cond; };
struct Rel { u32 h, t; int cst; std::vector<u32> w; };
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }

int main(int argc, char** argv) {
  if (argc < 5) return 1;
  Kmb K; K.load(argv[1]);
  const u32 NQ = K.nq, NB = K.nb;
  std::vector<Prog> P; P.reserve(K.nops);
  { KDec d(K); KOp p; while (d.next(p)) P.push_back({p.op, p.base, (u16)p.q[0], (u16)p.q[1], (u16)p.q[2], p.bit, p.hascond ? p.cond : 0xffffffffu}); }
  std::vector<u8>().swap(K.d);
  const std::string dir = argv[2];
  std::vector<u32> Wl; for (char* tok = strtok(argv[3], ","); tok; tok = strtok(nullptr, ",")) Wl.push_back((u32)strtoul(tok, nullptr, 10));
  std::vector<Rel> R;
  for (int a = 4; a < argc; a++) {
    Rel r; int n, used; const char* s = argv[a];
    if (sscanf(s, "%u %u %d %d%n", &r.h, &r.t, &r.cst, &n, &used) != 4) return 2;
    s += used; for (int i = 0; i < n; i++) { u32 q; int u; if (sscanf(s, "%u%n", &q, &u) != 1) return 2; r.w.push_back(q); s += u; }
    R.push_back(r);
  }
  std::vector<u32> pp; for (u32 i = 0; i < P.size(); i++) if (P[i].base == OP_POP) pp.push_back(i);
  const int NW = 64;  // 4096 random lanes
  for (size_t ri = 0; ri < R.size(); ri++) {
    const Rel& r = R[ri];
    if (P[r.h].base != OP_HMR) { printf("rel %zu: op %u is not a measurement\n", ri, r.h); return 3; }
    const u32 qm = P[r.h].q0;
    for (u32 W : Wl) {
      const u32 s = r.h > W ? r.h - W : 0;
      // condition stack at s
      std::vector<u32> st; for (u32 i : pp) { if (i >= s) break; if (P[i].op & 128) st.push_back(i); else if (!st.empty()) st.pop_back(); }
      // ---- random-state test
      std::vector<u64> q((size_t)NQ * NW), b((size_t)(NB + 16) * NW), latch(NW, 0);
      u64 seed = mix(1234567 + 99 * ri + W);
      for (auto& x : q) x = mix(seed += 0x9E3779B97F4A7C15ULL);
      for (auto& x : b) x = mix(seed += 0x9E3779B97F4A7C15ULL);
      std::vector<std::vector<u64>> stk; std::vector<u64> top(NW, ~0ULL), cm(NW);
      for (u32 i : st) { stk.push_back(top); const u32 c = P[i].cond; for (int k = 0; k < NW; k++) top[k] &= (c >> 31) ? ~b[(size_t)(c & 0x7fffffffu) * NW + k] : b[(size_t)(c & 0x7fffffffu) * NW + k]; }
      for (u32 i = s; i < r.t; i++) {
        const Prog& p = P[i];
        if (i == r.h) memcpy(latch.data(), &q[(size_t)qm * NW], 8 * NW);
        if (p.base == OP_POP) {
          if (p.op & 128) { stk.push_back(top); const u64 inv = (p.cond >> 31) ? ~0ULL : 0; const u64* c = &b[(size_t)(p.cond & 0x7fffffffu) * NW]; for (int k = 0; k < NW; k++) top[k] &= c[k] ^ inv; }
          else if (!stk.empty()) { top = stk.back(); stk.pop_back(); }
          continue;
        }
        if (p.cond != 0xffffffffu) { const u64 inv = (p.cond >> 31) ? ~0ULL : 0; const u64* c = &b[(size_t)(p.cond & 0x7fffffffu) * NW]; for (int k = 0; k < NW; k++) cm[k] = top[k] & (c[k] ^ inv); }
        else cm = top;
        u64* a = &q[(size_t)p.q0 * NW]; u64* c1 = &q[(size_t)p.q1 * NW]; u64* c2 = &q[(size_t)p.q2 * NW];
        u64* bb = &b[(size_t)p.bit * NW];
        switch (p.base) {
          case OP_X: for (int k = 0; k < NW; k++) a[k] ^= cm[k]; break;
          case OP_R: for (int k = 0; k < NW; k++) a[k] &= ~cm[k]; break;
          case OP_CX: for (int k = 0; k < NW; k++) c1[k] ^= a[k] & cm[k]; break;
          case OP_CCX: for (int k = 0; k < NW; k++) c2[k] ^= a[k] & c1[k] & cm[k]; break;
          case OP_SWAP: for (int k = 0; k < NW; k++) { const u64 y = (a[k] ^ c1[k]) & cm[k]; a[k] ^= y; c1[k] ^= y; } break;
          case OP_CSWAP: for (int k = 0; k < NW; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= y; c2[k] ^= y; } break;
          case OP_HMR: for (int k = 0; k < NW; k++) { const u64 rr = mix(seed += 0x9E3779B97F4A7C15ULL); a[k] &= ~cm[k]; bb[k] = (bb[k] & ~cm[k]) | (rr & cm[k]); } break;
          case OP_BS0: for (int k = 0; k < NW; k++) bb[k] &= ~cm[k]; break;
          case OP_BS1: for (int k = 0; k < NW; k++) bb[k] |= cm[k]; break;
          case OP_BINV: for (int k = 0; k < NW; k++) bb[k] ^= cm[k]; break;
          default: break;  // phase-only operations do not change values
        }
      }
      u64 nv = 0; for (int k = 0; k < NW; k++) { u64 x = latch[k] ^ (r.cst ? ~0ULL : 0); for (u32 w : r.w) x ^= q[(size_t)w * NW + k]; nv += __builtin_popcountll(x); }
      printf("rel %zu W %u: random-state test violations %" PRIu64 " of %d\n", ri, W, nv, 64 * NW); fflush(stdout);
      // ---- backward cone for SAT
      struct Node { u32 pos; i32 parent; };
      std::vector<Node> nodes; std::vector<i32> at(r.t - s + 1, -1); i32 tp = -1;
      for (u32 i : st) { nodes.push_back({i, tp}); tp = (i32)nodes.size() - 1; }
      std::set<u32> outer; for (i32 k = tp; k >= 0; k = nodes[k].parent) outer.insert(nodes[k].pos);
      for (u32 i = s; i < r.t; i++) { at[i - s] = tp; const Prog& p = P[i]; if (p.base == OP_POP) { if (p.op & 128) { nodes.push_back({i, tp}); tp = (i32)nodes.size() - 1; } else if (tp >= 0) tp = nodes[tp].parent; } }
      std::vector<u8> liveQ(NQ, 0); std::set<u32> liveB; std::set<u32> needPush; bool liveV = true;
      auto condsOf = [&](u32 i) { std::vector<std::pair<u32, i64>> v; for (i32 k = at[i - s]; k >= 0; k = nodes[k].parent) v.push_back({P[nodes[k].pos].cond, (i64)nodes[k].pos});
        if (P[i].cond != 0xffffffffu && P[i].base != OP_POP) v.push_back({P[i].cond, -1}); return v; };
      auto useConds = [&](const std::vector<std::pair<u32, i64>>& v) { for (auto& x : v) { if (x.second >= 0) needPush.insert((u32)x.second); else liveB.insert(x.first & 0x7fffffffu); } };
      for (u32 w : r.w) liveQ[w] = 1;
      std::vector<std::pair<u32, int>> keep; std::set<u32> capture;  // (op, kind 0 = op, 1 = latch)
      for (u32 i = r.t; i-- > s;) {
        const Prog& p = P[i];
        if (p.base == OP_POP) { if ((p.op & 128) && needPush.count(i)) { liveB.insert(p.cond & 0x7fffffffu); capture.insert(i); } if (i == r.h) return 3; continue; }
        bool rel = false;
        switch (p.base) {
          case OP_X: case OP_R: rel = liveQ[p.q0]; break;
          case OP_CX: rel = liveQ[p.q1]; if (rel) liveQ[p.q0] = 1; break;
          case OP_CCX: rel = liveQ[p.q2]; if (rel) { liveQ[p.q0] = 1; liveQ[p.q1] = 1; } break;
          case OP_SWAP: rel = liveQ[p.q0] || liveQ[p.q1]; if (rel) { liveQ[p.q0] = 1; liveQ[p.q1] = 1; } break;
          case OP_CSWAP: rel = liveQ[p.q1] || liveQ[p.q2]; if (rel) { liveQ[p.q0] = liveQ[p.q1] = liveQ[p.q2] = 1; } break;
          case OP_HMR: rel = liveQ[p.q0] || liveB.count(p.bit); break;
          case OP_BS0: case OP_BS1: case OP_BINV: rel = liveB.count(p.bit); break;
          default: break;
        }
        if (rel) { keep.push_back({i, 0}); useConds(condsOf(i)); }
        if (i == r.h && liveV) { keep.push_back({i, 1}); liveQ[qm] = 1; }  // latch happens just before the measurement
      }
      std::vector<u32> pre; for (u32 pos : outer) if (needPush.count(pos)) pre.push_back(pos);
      std::reverse(keep.begin(), keep.end());
      const std::string fn = dir + "/r" + std::to_string(ri) + "_" + std::to_string(W) + ".txt";
      FILE* f = fopen(fn.c_str(), "w");
      fprintf(f, "# rel %zu h %u t %u W %u qm %u const %d comb", ri, r.h, r.t, W, qm, r.cst); for (u32 w : r.w) fprintf(f, " %u", w); fprintf(f, " nq %u\n", NQ);
      for (u32 pos : pre) fprintf(f, "F %u %u\n", pos, P[pos].cond & 0x7fffffffu);
      // exact start-of-window facts: a wire whose last write is an unconditional reset/measurement (or that was never
      // written and is not a syndrome wire) is 0; a bit last set by an unconditional BIT_STORE is constant
      {
        std::vector<u8> zq(NQ, 1); std::vector<u8> isS(NQ, 0);
        for (int ii = 0; K.regs.count("S" + std::to_string(ii)); ii++) for (u32 id : K.regs["S" + std::to_string(ii)]) { isS[id & 0x7fffffffu] = 1; zq[id & 0x7fffffffu] = 0; }
        std::vector<i32> kb(NB + 16, -1);  // -1 unknown, 0 or 1 constant
        std::vector<u8> isE(NB + 16, 0); for (int jj = 0; K.regs.count("E" + std::to_string(jj)); jj++) for (u32 id : K.regs["E" + std::to_string(jj)]) isE[id & 0x7fffffffu] = 1;
        for (u32 b0 = 0; b0 < NB; b0++) if (!isE[b0]) kb[b0] = 0;
        int depth = 0;
        for (u32 i = 0; i < s; i++) {
          const Prog& p = P[i];
          if (p.base == OP_POP) { if (p.op & 128) depth++; else depth--; continue; }
          const bool uncond = depth == 0 && p.cond == 0xffffffffu;
          switch (p.base) {
            case OP_X: case OP_CX: case OP_CCX: { const u32 t = p.base == OP_X ? p.q0 : p.base == OP_CX ? p.q1 : p.q2; zq[t] = 0; } break;
            case OP_SWAP: zq[p.q0] = 0; zq[p.q1] = 0; break;
            case OP_CSWAP: zq[p.q1] = 0; zq[p.q2] = 0; break;
            case OP_R: if (uncond) zq[p.q0] = 1; break;
            case OP_HMR: if (uncond) zq[p.q0] = 1; kb[p.bit] = -1; break;
            case OP_BS0: kb[p.bit] = uncond ? 0 : (kb[p.bit] == 0 ? 0 : -1); break;
            case OP_BS1: kb[p.bit] = uncond ? 1 : (kb[p.bit] == 1 ? 1 : -1); break;
            case OP_BINV: kb[p.bit] = (uncond && kb[p.bit] >= 0) ? 1 - kb[p.bit] : -1; break;
            default: break;
          }
        }
        u32 nz = 0; for (u32 w = 0; w < NQ; w++) if (zq[w]) { fprintf(f, "Z %u\n", w); nz++; }
        u32 nk = 0; for (u32 b0 : liveB) if (kb[b0] >= 0) { fprintf(f, "K %u %d\n", b0, kb[b0]); nk++; }
        printf("rel %zu W %u: start facts: %u wires zero, %u live bits constant\n", ri, W, nz, nk);
      }
      auto line = [&](u32 i) { const Prog& p = P[i]; const int cat = (p.op >> 4) & 3; const auto v = condsOf(i);
        fprintf(f, "O %u %u %u %u %u %zu", p.base, cat >= 1 ? p.q0 : 0, cat >= 2 ? p.q1 : 0, cat >= 3 ? p.q2 : 0, (p.op & 64) ? p.bit : 0, v.size());
        for (auto& x : v) fprintf(f, " %u %u %lld", x.first & 0x7fffffffu, x.first >> 31, (long long)x.second);
        fprintf(f, "\n"); };
      auto ki = keep.begin(); auto ca = capture.begin();
      while (ki != keep.end() || ca != capture.end()) {
        if (ca != capture.end() && (ki == keep.end() || *ca < ki->first)) { fprintf(f, "P %u %u\n", *ca, P[*ca].cond & 0x7fffffffu); ++ca; }
        else { if (ki->second) fprintf(f, "V %u\n", qm); else line(ki->first); ++ki; }
      }
      fclose(f);
      printf("rel %zu W %u: cone %zu ops\n", ri, W, keep.size()); fflush(stdout);
    }
  }
  return 0;
}
