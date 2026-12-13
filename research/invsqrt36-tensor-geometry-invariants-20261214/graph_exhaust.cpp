#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>
#include "proofs_13527/spec_G6.h"
struct Sub {uint64_t s; std::array<int,3> b; std::array<int,52> labels;};
int rank(std::array<uint16_t,8> m){uint16_t piv[16]={};int r=0;for(auto v:m)while(v){int j=31-__builtin_clz((unsigned)v);if(piv[j])v^=piv[j];else{piv[j]=v;++r;break;}}return r;}
int main(){std::map<uint64_t,std::array<int,3>> bases;for(int a=1;a<64;a++)for(int b=a+1;b<64;b++)for(int c=b+1;c<64;c++){if(c==(a^b))continue;uint64_t s=0;for(int i=0;i<8;i++){int j=((i&1)?a:0)^((i&2)?b:0)^((i&4)?c:0);s|=1ULL<<j;}if(__builtin_popcountll(s)==8)bases.try_emplace(s,std::array<int,3>{a,b,c});}std::array<int,52> rows{};for(int i=0;i<52;i++)for(int j=0;j<6;j++)rows[i]|=((X_G[j]>>i)&1)<<j;std::vector<Sub> ss;for(auto [s,b]:bases){Sub t{s,b,{}};for(int i=0;i<52;i++)for(int j=0;j<3;j++)t.labels[i]|=__builtin_parity((unsigned)(rows[i]&b[j]))<<j;ss.push_back(t);}long long hist[9]={};int best=9;Sub ba{},bb{};std::array<uint16_t,8> bm{};for(auto &a:ss)for(auto &b:ss){if((a.s&b.s)!=1)continue;std::array<uint16_t,8> m{};for(int i=0;i<52;i++)m[a.labels[i]]|=1u<<(b.labels[i]+8*((G_TARGET>>i)&1));int r=rank(m);hist[r]++;if(r<best){best=r;ba=a;bb=b;bm=m;}}
std::cout<<"subspaces="<<ss.size()<<"\n";long long total=0;for(int j=0;j<=8;j++){total+=hist[j];std::cout<<"rank "<<j<<" count="<<hist[j]<<"\n";}std::cout<<"total="<<total<<" min="<<best<<"\n";std::cout<<"basis ";for(int x:ba.b)std::cout<<x<<" ";for(int x:bb.b)std::cout<<x<<" ";std::cout<<"\nmatrix ";for(int x:bm)std::cout<<x<<" ";std::cout<<"\n";
}
