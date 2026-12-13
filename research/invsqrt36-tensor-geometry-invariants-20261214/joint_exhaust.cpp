#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <vector>
#include "degree4.h"
struct Sub {uint64_t s; std::array<int,3> b; std::array<int,64> labels;};
int rank(uint64_t m){uint16_t piv[9]={};int r=0;for(int i=0;i<8;i++){unsigned v=(m&255)|256;m>>=8;while(v){int j=31-__builtin_clz(v);if(piv[j])v^=piv[j];else{piv[j]=v;++r;break;}}}return r;}
int main(){std::map<uint64_t,std::array<int,3>> bases;for(int a=1;a<64;a++)for(int b=a+1;b<64;b++)for(int c=b+1;c<64;c++){if(c==(a^b))continue;uint64_t s=0;for(int i=0;i<8;i++){int j=((i&1)?a:0)^((i&2)?b:0)^((i&4)?c:0);s|=1ULL<<j;}if(__builtin_popcountll(s)==8)bases.try_emplace(s,std::array<int,3>{a,b,c});}std::vector<Sub> ss;for(auto [s,b]:bases){Sub t{s,b,{}};for(int i=0;i<64;i++)for(int j=0;j<3;j++)t.labels[i]|=__builtin_parity((unsigned)(i&b[j]))<<j;ss.push_back(t);}long long hist[9]={};int best=9;Sub ba{},bb{};uint64_t bm=0;int bestcoeff=0;for(auto &a:ss)for(auto &b:ss){if((a.s&b.s)!=1)continue;uint64_t u[7]={};for(int i=0;i<64;i++){uint64_t mask=1ULL<<(8*a.labels[i]+b.labels[i]);if(BASE>>i&1)u[0]|=mask;for(int k=0;k<6;k++)if(KER[k]>>i&1)u[k+1]|=mask;}
uint64_t t=u[0];for(int k=0;k<64;k++){if(k)t^=u[1+__builtin_ctz((unsigned)k)];int r=rank(t);hist[r]++;if(r<best){best=r;ba=a;bb=b;bm=t;bestcoeff=k^(k>>1);}}}
std::cout<<"subspaces="<<ss.size()<<"\n";long long total=0;for(int j=0;j<=8;j++){total+=hist[j];std::cout<<"rank "<<j<<" count="<<hist[j]<<"\n";}std::cout<<"total="<<total<<" min="<<best<<"\n";std::cout<<"basis ";for(int x:ba.b)std::cout<<x<<" ";for(int x:bb.b)std::cout<<x<<" ";std::cout<<"\ncoefficient "<<bestcoeff<<"\nrows ";for(int i=0;i<8;i++)std::cout<<((bm>>(8*i))&255)<<" ";std::cout<<"\n";
}
