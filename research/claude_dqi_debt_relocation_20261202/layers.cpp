// layers: global layer decomposition of the Toffoli stream into bilinear layers (cut at the first CCX that reads a
// product-bearing wire).  usage: layers kmb out.tsv [maxrank_n=30000]
#include "kmbs.h"
#include <bitset>
#include <set>
#include <fstream>
typedef std::bitset<900> B9;
struct Basis {
  std::vector<B9> b; std::vector<int> piv; int r = 0;
  void add(const B9& v0) {
    B9 v = v0;
    for (size_t k = 0; k < b.size(); k++) if (v[piv[k]]) v ^= b[k];
    int p = -1; for (int i = 0; i < 900; i++) if (v[i]) { p = i; break; }
    if (p >= 0) { b.push_back(v); piv.push_back(p); r++; }
  }
};
int main(int argc, char** argv) {
  KmbS K; K.parse(argv[1]); std::ofstream fo(argv[2]); u64 maxn = argc > 3 ? strtoull(argv[3], 0, 10) : 30000;
  const u32 NQ = K.H.nq;
  std::vector<B9> L(NQ); std::vector<std::vector<u64>> Qv(NQ); std::vector<u8> hasQ(NQ, 0), fresh(NQ, 1); std::vector<B9> basisE(NQ);
  for (u32 w = 0; w < NQ; w++) basisE[w][w] = 1;
  std::vector<B9> A, Bv; u64 nccx = 0, nccz = 0, ncswap = 0, nguard = 0; u64 firstop = ~0ULL, lastop = 0; u64 nlayer = 0;
  std::vector<u32> touched;  // wires that left the fresh state in this layer
  int depth = 0;
  fo << "# layer first_op last_op n nCCX nCCZ nCSWAP nGuard rankA rankB rankAB rankO nout\n";
  auto getL = [&](u32 w) -> B9& { if (fresh[w]) { L[w] = basisE[w]; fresh[w] = 0; touched.push_back(w); } return L[w]; };
  auto closeLayer = [&]() {
    u64 n = A.size();
    if (n + nccz + ncswap > 0) {
      int rA = 0, rB = 0, rAB = 0, rO = 0, nout = 0;
      if (n > 0 && n <= maxn) {
        Basis ba, bb, bab, bo; std::vector<B9> outs(n);
        for (u64 k = 0; k < n; k++) { ba.add(A[k]); bb.add(Bv[k]); bab.add(A[k]); bab.add(Bv[k]); }
        for (u32 w : touched) if (hasQ[w]) {
          bool any = false;
          for (size_t wi = 0; wi < Qv[w].size(); wi++) { u64 x = Qv[w][wi]; while (x) { int b = __builtin_ctzll(x); x &= x - 1; u64 k = wi * 64 + b; if (k < n) { outs[k][w] = 1; any = true; } } }
          if (any) nout++;
        }
        for (u64 k = 0; k < n; k++) bo.add(outs[k]);
        rA = ba.r; rB = bb.r; rAB = bab.r; rO = bo.r;
      }
      fo << nlayer << '\t' << firstop << '\t' << lastop << '\t' << (n + nccz + ncswap) << '\t' << nccx << '\t' << nccz << '\t' << ncswap << '\t' << nguard << '\t' << rA << '\t' << rB << '\t' << rAB << '\t' << rO << '\t' << nout << '\n';
      nlayer++;
    }
    for (u32 w : touched) { fresh[w] = 1; hasQ[w] = 0; Qv[w].clear(); }
    touched.clear(); A.clear(); Bv.clear(); nccx = nccz = ncswap = nguard = 0; firstop = ~0ULL; lastop = 0;
  };
  auto freshen = [&](u32 w) { if (!fresh[w]) { /* leave touched list; just reset state */ } fresh[w] = 1; hasQ[w] = 0; Qv[w].clear(); };
  SDec d(K); SOp o;
  while (d.next(o)) {
    if (o.op == 0x81) { depth++; continue; }
    if (o.op == 0x01) { depth--; continue; }
    if (o.cat == 0) continue;
    bool cond = depth > 0 || (o.op & 128);
    switch (o.base) {
      case 0x21: {
        u32 c = o.q[0], t = o.q[1];
        if (cond) { freshen(t); break; }
        B9 lc = getL(c); B9& lt = getL(t); lt ^= lc;
        if (hasQ[c]) { auto& qt = Qv[t]; if (qt.size() < Qv[c].size()) qt.resize(Qv[c].size(), 0); for (size_t i = 0; i < Qv[c].size(); i++) qt[i] ^= Qv[c][i]; hasQ[t] = 1; }
        break; }
      case 0x31: {
        u32 x = o.q[0], y = o.q[1], t = o.q[2];
        if (hasQ[x] || hasQ[y]) closeLayer();
        if (firstop == ~0ULL) firstop = o.i; lastop = o.i;
        if (cond) nguard++;
        B9 lx = getL(x), ly = getL(y); getL(t);
        u64 k = A.size(); A.push_back(lx); Bv.push_back(ly); nccx++;
        if (cond) { /* guarded term still counts as a term of this layer */ }
        auto& qt = Qv[t]; if (qt.size() < (k >> 6) + 1) qt.resize((k >> 6) + 1, 0); qt[k >> 6] ^= (1ULL << (k & 63)); hasQ[t] = 1;
        break; }
      case 0x30: {
        if (hasQ[o.q[0]] || hasQ[o.q[1]] || hasQ[o.q[2]]) closeLayer();
        if (firstop == ~0ULL) firstop = o.i; lastop = o.i; if (cond) nguard++; nccz++; break; }
      case 0x32: {
        closeLayer(); freshen(o.q[1]); freshen(o.q[2]); if (firstop == ~0ULL) firstop = o.i; lastop = o.i; ncswap++; break; }
      case 0x22: {
        u32 x = o.q[0], y = o.q[1];
        if (cond) { freshen(x); freshen(y); break; }
        B9 lx = getL(x), ly = getL(y); L[x] = ly; L[y] = lx; std::swap(Qv[x], Qv[y]); std::swap(hasQ[x], hasQ[y]); break; }
      case 0x12: case 0x50: { u32 w = o.q[0]; if (cond) { freshen(w); break; } fresh[w] = 0; touched.push_back(w); L[w].reset(); hasQ[w] = 0; Qv[w].clear(); break; }
      case 0x11: break;
      default: break;
    }
  }
  closeLayer();
  return 0;
}
