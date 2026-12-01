// SPDX-License-Identifier: Apache-2.0
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
struct Stat{u64 l,r,n=0;map<int,u64> cnt;map<u32,u64> b,g;};
static void stats(Stat&s){
 if(s.n==0)return;
 cout<<"BLOCK "<<s.l<<" "<<s.r<<" n "<<s.n;
 for(auto [k,n]:s.cnt)cout<<" "<<k<<":"<<n;
 cout<<" b_distinct "<<s.b.size()<<" g_distinct "<<s.g.size();
 auto out=[&](auto&m){vector<pair<u64,u32>> x;for(auto [k,n]:m)x.push_back({n,k});sort(x.rbegin(),x.rend());for(size_t j=0;j<min<size_t>(x.size(),12);j++)cout<<" "<<x[j].second<<":"<<x[j].first;};
 cout<<" B";out(s.b);cout<<" G";out(s.g);cout<<"\n";
}
int main(int ac,char**av){
 assert(ac==2);Kmb k;k.load(av[1]);assert(k.nq==900&&k.nops==132046043);
 KDec d(k);KOp o;int depth=0;Stat s;u64 end=0;
 map<u32,pair<u64,u64>> zguards;map<u32,u64> zw;
 while(d.next(o)){
  u64 i=d.i-1;int op=o.base;
  if(i<81000000||i>=106000000)continue;
  if(!s.n)s.l=i;s.r=i+1;s.n++;s.cnt[op]++;
  if(o.hasbit)s.b[o.bit]++;
  if(o.hascond)s.g[o.cond&0x7fffffff]++;
  if((i+1)%1000000==0||i==99737641||i==104715295){stats(s);s={};}
  if(op==OP_Z&&o.hascond){u32 b=o.cond&0x7fffffff;auto &v=zguards[b];if(!v.first)v.first=i;v.second=i;zw[b]++;}
  if(i>=99734000&&i<99737567&&op==OP_Z)cout<<"NEAR_PHASE "<<i<<" q "<<o.q[0]<<" bit "<<o.cond<<"\n";
 }
 stats(s);vector<pair<u64,u32>> a;for(auto [g,n]:zw)a.push_back({n,g});sort(a.rbegin(),a.rend());cout<<"Z_GUARDS "<<a.size()<<"\n";for(size_t j=0;j<min<size_t>(a.size(),120);j++){auto[n,g]=a[j];cout<<"ZG "<<g<<" n "<<n<<" first "<<zguards[g].first<<" last "<<zguards[g].second<<"\n";}
}
