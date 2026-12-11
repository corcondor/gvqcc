// dupmine v3 (own tool, w_push34): same-layer, same-condition-instance gates whose two control forms are identical as AFFINE forms of
// the wire values at the start of the layer.  Their products are then identical for every state, so one Toffoli can serve both.
// Correct handling of condition scopes: inside one scope instance the scope condition is assumed true (all gates compared share
// the instance, so if it is false nothing in it executes); every wire modified inside a scope is re-based (made unknown) when the
// scope closes; op-level conditioned linear ops re-base their target; re-basing a wire already used in the layer closes the layer,
// so one layer never holds two different values of the same base index.
// usage: dupmine kmb unused out.tsv
#include "kmbs.h"
#include <bitset>
#include <set>
#include <map>
#include <unordered_map>
#include <fstream>
typedef std::bitset<900> B9;
#include <random>
static int idRankOf(const std::vector<const std::bitset<900>*>& A, const std::vector<const std::bitset<900>*>& Bv) {
  typedef std::bitset<900> B9x;
  const int n = (int)A.size(); if (n == 0) return 0;
  const int S = n + 64; const int sw = (S + 63) / 64;
  std::mt19937_64 rng(777ULL + n);
  std::vector<std::vector<u64>> rows(n, std::vector<u64>(sw, 0));
  for (int s = 0; s < S; s++) {
    B9x x; for (int i = 0; i < 900; i += 64) { u64 r = rng(); for (int j = 0; j < 64 && i + j < 900; j++) x[i + j] = (r >> j) & 1; }
    for (int k = 0; k < n; k++) { const int pa = (int)((*A[k] & x).count() & 1), pb = (int)((*Bv[k] & x).count() & 1); if (pa & pb) rows[k][s >> 6] |= 1ULL << (s & 63); }
  }
  std::vector<std::vector<u64>> basis(S); std::vector<char> has(S, 0); int rank = 0;
  for (int k = 0; k < n; k++) {
    std::vector<u64> r = rows[k];
    for (;;) {
      int w = 0; while (w < sw && r[w] == 0) w++;
      if (w == sw) break;
      const int pc = w * 64 + __builtin_ctzll(r[w]);
      if (!has[pc]) { has[pc] = 1; basis[pc] = r; rank++; break; }
      for (int x2 = w; x2 < sw; x2++) r[x2] ^= basis[pc][x2];
    }
  }
  return rank;
}

struct Gate { u64 op; u32 x, y, t; u8 ka, kb; u64 sig; B9 la, lb; std::vector<u32> cb; };
struct Scope { u64 inst; u32 cond; std::vector<u32> mods; };

int main(int argc, char** argv) {
  KmbS K; K.parse(argv[1]);
  std::ofstream fo(argv[3]);
  const u32 NQ = K.H.nq;
  std::vector<B9> L(NQ); std::vector<u8> Kc(NQ, 0); std::vector<std::vector<u64>> Qv(NQ); std::vector<u8> hasQ(NQ, 0), fresh(NQ, 1); std::vector<B9> basisE(NQ);
  for (u32 w = 0; w < NQ; w++) basisE[w][w] = 1;
  std::vector<Gate> G; std::vector<u32> touched; std::vector<Scope> scopes; u64 instCounter = 0;
  u64 totDef = 0, totGrp = 0; u64 nlayer = 0, nPairs = 0, nSameTarget = 0, nEps0 = 0, nGates = 0;
  fo << "# P layer sig rep_op dup_op | rep: x y t ka kb | dup(oriented): x y t ka kb | samet | rep cond ids | dup cond ids\n";
  auto getL = [&](u32 w) -> B9& { if (fresh[w]) { L[w] = basisE[w]; Kc[w] = 0; fresh[w] = 0; touched.push_back(w); } return L[w]; };
  auto closeLayer = [&]() {
    if (!G.empty()) {
      std::unordered_map<u64, std::vector<int>> byKey;
      std::hash<B9> hh;
      for (size_t k = 0; k < G.size(); k++) {
        u64 h1 = hh(G[k].la), h2 = hh(G[k].lb); if (h1 > h2) std::swap(h1, h2);
        u64 key = (h1 * 0x9E3779B97F4A7C15ULL) ^ (h2 * 0xC2B2AE3D27D4EB4FULL) ^ (G[k].sig * 0x165667B19E3779F9ULL);
        byKey[key].push_back((int)k);
      }
      for (auto& kv : byKey) {
        const auto& v = kv.second; if (v.size() < 2) continue;
        const Gate& R = G[v[0]];
        for (size_t i = 1; i < v.size(); i++) {
          const Gate& D = G[v[i]];
          bool straight = (D.la == R.la && D.lb == R.lb), swapped = (D.la == R.lb && D.lb == R.la);
          if (!(straight || swapped) || D.sig != R.sig) continue;
          u32 dx = D.x, dy = D.y; u8 dka = D.ka, dkb = D.kb;
          if (!straight) { std::swap(dx, dy); std::swap(dka, dkb); }
          const int samet = D.t == R.t;
          fo << "P " << nlayer << ' ' << R.sig << ' ' << R.op << ' ' << D.op << " | " << R.x << ' ' << R.y << ' ' << R.t << ' ' << (int)R.ka << ' ' << (int)R.kb << " | " << dx << ' ' << dy << ' ' << D.t << ' ' << (int)dka << ' ' << (int)dkb << " | " << samet << " | ";
          for (size_t q = 0; q < R.cb.size(); q++) fo << (q ? "," : "") << R.cb[q];
          fo << " | ";
          for (size_t q = 0; q < D.cb.size(); q++) fo << (q ? "," : "") << D.cb[q];
          fo << '\n';
          nPairs++; if (samet) nSameTarget++; if ((dka ^ R.ka) == 0 && (dkb ^ R.kb) == 0) nEps0++;
        }
      }
    }
    if (G.size() >= 2) {
      std::unordered_map<u64, std::vector<int>> bySig;
      for (size_t k = 0; k < G.size(); k++) bySig[G[k].sig].push_back((int)k);
      for (auto& kv : bySig) {
        const auto& v = kv.second; if (v.size() < 2) continue;
        std::vector<const B9*> pa, pb; for (int k : v) { pa.push_back(&G[k].la); pb.push_back(&G[k].lb); }
        const int r = idRankOf(pa, pb); const int def = (int)v.size() - r;
        totDef += def; totGrp += v.size();
        if (def > 0) fo << "D " << nlayer << " " << G[v[0]].op << " n " << v.size() << " rank " << r << " def " << def << "\n";
      }
    }
    nlayer++;
    for (u32 w : touched) { fresh[w] = 1; hasQ[w] = 0; Qv[w].clear(); }
    touched.clear(); G.clear();
  };
  // make the value of w unknown (a new base variable); closes the layer if w was already used in it
  auto rebase = [&](u32 w) { if (!fresh[w]) closeLayer(); fresh[w] = 1; hasQ[w] = 0; Qv[w].clear(); };
  auto markMod = [&](u32 w) { if (!scopes.empty()) scopes.back().mods.push_back(w); };
  SDec d(K); SOp o;
  while (d.next(o)) {
    if (o.op == 0x81) { scopes.push_back({++instCounter, o.cond, {}}); continue; }
    if (o.op == 0x01) {
      if (!scopes.empty()) { std::vector<u32> mods; mods.swap(scopes.back().mods); scopes.pop_back(); for (u32 w : mods) rebase(w); }
      continue;
    }
    if (o.cat == 0) continue;
    const bool oc = (o.op & 128) != 0;   // op-level classical condition
    switch (o.base) {
      case 0x21: {
        u32 c = o.q[0], t = o.q[1];
        if (oc) { rebase(t); markMod(t); break; }
        B9 lc = getL(c); B9& lt = getL(t); lt ^= lc; Kc[t] ^= Kc[c]; markMod(t);
        if (hasQ[c]) { auto& qt = Qv[t]; if (qt.size() < Qv[c].size()) qt.resize(Qv[c].size(), 0); for (size_t i = 0; i < Qv[c].size(); i++) qt[i] ^= Qv[c][i]; hasQ[t] = 1; }
        break; }
      case 0x11: { u32 w = o.q[0]; if (oc) { rebase(w); markMod(w); break; } getL(w); Kc[w] ^= 1; markMod(w); break; }
      case 0x31: {
        u32 x = o.q[0], y = o.q[1], t = o.q[2];
        if (hasQ[x] || hasQ[y]) closeLayer();
        getL(x); getL(y); getL(t); markMod(t);
        Gate g; g.op = o.i; g.x = x; g.y = y; g.t = t; g.ka = Kc[x]; g.kb = Kc[y]; g.la = L[x]; g.lb = L[y];
        u64 sg = 1469598103934665603ULL; for (auto& s : scopes) { sg = (sg ^ s.inst) * 1099511628211ULL; sg = (sg ^ (u64)s.cond) * 1099511628211ULL; }
        if (oc) sg = (sg ^ (((u64)o.cond) + 7919)) * 1099511628211ULL;
        g.sig = sg; for (auto& s : scopes) g.cb.push_back(s.cond); if (oc) g.cb.push_back(o.cond);
        const u64 k = G.size(); G.push_back(g); nGates++;
        auto& qt = Qv[t]; if (qt.size() < (k >> 6) + 1) qt.resize((k >> 6) + 1, 0); qt[k >> 6] ^= (1ULL << (k & 63)); hasQ[t] = 1;
        break; }
      case 0x30: { if (hasQ[o.q[0]] || hasQ[o.q[1]] || hasQ[o.q[2]]) closeLayer(); break; }
      case 0x32: { closeLayer(); rebase(o.q[1]); rebase(o.q[2]); markMod(o.q[1]); markMod(o.q[2]); break; }
      case 0x22: {
        u32 x = o.q[0], y = o.q[1];
        if (oc) { rebase(x); rebase(y); markMod(x); markMod(y); break; }
        getL(x); getL(y); std::swap(L[x], L[y]); std::swap(Kc[x], Kc[y]); std::swap(Qv[x], Qv[y]); std::swap(hasQ[x], hasQ[y]); markMod(x); markMod(y); break; }
      case 0x12: case 0x50: { u32 w = o.q[0]; if (oc) { rebase(w); markMod(w); break; } if (fresh[w]) touched.push_back(w); fresh[w] = 0; L[w].reset(); Kc[w] = 0; hasQ[w] = 0; Qv[w].clear(); markMod(w); break; }
      default: break;
    }
  }
  closeLayer();
  printf("RANK identity-level deficiency %" PRIu64 " over %" PRIu64 " gates in groups\n", totDef, totGrp);
  printf("SUMMARY gates %" PRIu64 ", duplicate pairs %" PRIu64 ", same target %" PRIu64 ", identical constants (eps=0) %" PRIu64 "\n", nGates, nPairs, nSameTarget, nEps0);
  return 0;
}
