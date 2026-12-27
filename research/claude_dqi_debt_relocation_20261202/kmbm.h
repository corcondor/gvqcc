// In-memory KMB v2 reader (copied from w_push31/dqi, own code).
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
typedef uint8_t u8; typedef uint16_t u16; typedef uint32_t u32; typedef uint64_t u64; typedef int32_t i32; typedef int64_t i64;

#ifdef _WIN32
#define fseeko fseeko64
#define ftello ftello64
#endif

struct KOp { u8 op, base; u32 q[3]; u32 bit, cond; bool hasbit, hascond; int nq; };

struct Kmb {
  std::vector<u8> d;
  u32 version = 0, nq = 0, nb = 0, nreg = 0; u64 nops = 0, h9[9] = {0};
  size_t off[16] = {0}, len[16] = {0};
  std::map<std::string, std::vector<u32>> regs;
  void load(const char* path) {
    FILE* f = fopen(path, "rb"); if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(2); }
    fseeko(f, 0, SEEK_END); size_t n = (size_t)ftello(f); fseeko(f, 0, SEEK_SET);
    d.resize(n); if (fread(d.data(), 1, n, f) != n) { fprintf(stderr, "short read\n"); exit(2); } fclose(f);
    u32 h4[4]; memcpy(h4, &d[16], 16); memcpy(h9, &d[32], 72);
    version = h4[0]; nq = h4[1]; nb = h4[2]; nreg = h4[3]; nops = h9[0];
    size_t pos = 104;
    while (pos + 16 <= n) {
      u64 ih[2]; memcpy(ih, &d[pos], 16); pos += 16;
      if (ih[0] == 0) {
        u32 ver, w; memcpy(&ver, &d[pos], 4); memcpy(&w, &d[pos + 4], 4);
        size_t nl = ih[1] - 8 - 4ull * w;
        std::string name((const char*)&d[pos + 8], nl);
        std::vector<u32> ids(w); memcpy(ids.data(), &d[pos + 8 + nl], 4ull * w);
        regs[name] = ids;
      } else if (ih[0] < 16) { off[ih[0]] = pos; len[ih[0]] = ih[1]; }
      pos += ih[1];
    }
  }
};

struct KDec {
  const Kmb& k; u64 i = 0; size_t c[10];
  explicit KDec(const Kmb& kk) : k(kk) { for (int s = 1; s <= 9; s++) c[s] = k.off[s]; }
  inline u32 g32(int s) { u32 v; memcpy(&v, &k.d[c[s]], 4); c[s] += 4; return v; }
  inline bool next(KOp& o) {
    if (i >= k.nops) return false;
    u8 op = k.d[c[1]++];
    o.op = op; o.base = op & 127; int cat = (op >> 4) & 3; o.nq = cat;
    o.q[0] = o.q[1] = o.q[2] = 0;
    if (cat == 3) { o.q[0] = g32(2); o.q[1] = g32(3); o.q[2] = g32(4); }
    else if (cat == 2) { o.q[0] = g32(5); o.q[1] = g32(6); }
    else if (cat == 1) { o.q[0] = g32(7); }
    o.hasbit = (op & 64) != 0; o.bit = o.hasbit ? g32(8) : 0;
    o.hascond = (op & 128) != 0; o.cond = o.hascond ? g32(9) : 0;
    i++; return true;
  }
};

enum { OP_NEG = 0, OP_POP = 1, OP_Z = 16, OP_X = 17, OP_R = 18, OP_CZ = 32, OP_CX = 33, OP_SWAP = 34, OP_CCZ = 48, OP_CCX = 49,
       OP_CSWAP = 50, OP_BS0 = 64, OP_BS1 = 65, OP_BINV = 66, OP_HMR = 80 };
