// SPDX-License-Identifier: Apache-2.0
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
using U=uint32_t;
template<size_t N> int rank(std::array<U,N> a) {
  std::array<U,N> basis{}; int r=0;
  for(U x:a) while(x){int k=31-__builtin_clz(x);assert(k<int(N));if(basis[k])x^=basis[k];else{basis[k]=x;r++;break;}}
  return r;
}
int main(int argc,char**argv){
  assert(argc==2);std::ifstream in(argv[1]);std::array<std::array<U,12>,12>A{};
  for(auto& a:A) for(auto& x:a){in>>x;assert(in&&x<4096);}
  std::array<U,12> v{};for(U i=1;i<4096;i++){auto& d=A[__builtin_ctz(i)];for(int j=0;j<12;j++)v[j]^=d[j];assert(rank(v)==12);}
  std::array<std::array<U,24>,24>M{};
  for(int i=0;i<12;i++)for(int j=0;j<12;j++){M[i][j]=A[i][j];M[i+12][j]=A[i][j]|(A[i][j]<<12);M[i+12][j+12]=A[i][j];}
  std::array<U,24>w{};std::array<uint64_t,25>counts{};
  for(U i=1;i<(1u<<24);i++){auto& d=M[__builtin_ctz(i)];for(int j=0;j<24;j++)w[j]^=d[j];counts[rank(w)]++;}
  assert(counts[12]==4095&&counts[24]==16773120);std::cout<<"HIST 12:4095 24:16773120\n";
}
