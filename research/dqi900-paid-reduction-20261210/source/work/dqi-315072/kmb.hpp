#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <stdexcept>
#include <vector>
using U = uint64_t;
using I = uint32_t;
U rd(const unsigned char *p) {
  U r;
  memcpy(&r, p, 8);
  return r;
}
struct Op {
  I raw, a = 0, b = 0, t = 0, m = 0, c = 0;
  int code() const { return raw & 127; }
  int arity() const { return raw >> 4 & 3; }
  bool cond() const { return raw & 128; }
  bool paid() const { return code() >= 48 && code() <= 50; }
  bool operator==(const Op &) const = default;
};
struct KMB {
  unsigned char *p;
  U size, N;
  I Q, B;
  const unsigned char *cols[12] = {};
  U sizes[12] = {}, off[12] = {};
  const I *v[12] = {};
  KMB(const char *path) {
    HANDLE input = CreateFileA(path, GENERIC_READ, FILE_SHARE_READ, nullptr, OPEN_EXISTING,
                               FILE_ATTRIBUTE_NORMAL, nullptr);
    if (input == INVALID_HANDLE_VALUE) throw std::runtime_error("cannot open KMB");
    LARGE_INTEGER length;
    if (!GetFileSizeEx(input, &length)) { CloseHandle(input); throw std::runtime_error("KMB size"); }
    size = static_cast<U>(length.QuadPart);
    HANDLE map = CreateFileMappingA(input, nullptr, PAGE_READONLY, 0, 0, nullptr);
    CloseHandle(input);
    if (!map) throw std::runtime_error("cannot map KMB");
    p = static_cast<unsigned char *>(MapViewOfFile(map, FILE_MAP_READ, 0, 0, 0));
    CloseHandle(map);
    if (!p) throw std::runtime_error("cannot read KMB mapping");
    for (U pos = 104; pos < size;) {
      U t = rd(p + pos), n = rd(p + pos + 8);
      pos += 16;
      assert(pos + n <= size);
      if (t) {
        assert(t < 12);
        cols[t] = p + pos;
        sizes[t] = n;
      }
      pos += n;
    }
    memcpy(&Q, p + 20, 4);
    memcpy(&B, p + 24, 4);
    N = rd(p + 32);
    assert(sizes[1] == N);
    for (int j = 2; j <= 9; j++)
      v[j] = (const I *)cols[j];
  }
  Op next(U k) {
    Op o{cols[1][k]};
    switch (o.arity()) {
    case 1:
      o.a = v[7][off[7]++];
      break;
    case 2:
      o.a = v[5][off[5]++];
      o.b = v[6][off[6]++];
      break;
    case 3:
      o.a = v[2][off[2]++];
      o.b = v[3][off[3]++];
      o.t = v[4][off[4]++];
      break;
    }
    if (o.raw & 64)
      o.m = v[8][off[8]++];
    if (o.raw & 128)
      o.c = v[9][off[9]++];
    return o;
  }
  void check() {
    for (int j = 2; j <= 9; j++)
      assert(off[j] * 4 == sizes[j]);
  }
};
