// SPDX-License-Identifier: Apache-2.0
// Recover classical guards and their actual physical write locations.
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <deque>
#include <cassert>
#include <array>
#include <set>
#include <iostream>
#include <algorithm>
using namespace std;
constexpr u64 FIRST=99737808,LAST=104715296;
struct Rec{u64 i;KOp o;int depth;};
static void emit(const char*prefix,Rec r){
 auto o=r.o;cout<<prefix<<" "<<r.i<<" op "<<int(o.base)<<" depth "<<r.depth;
 for(int j=0;j<o.nq;j++)cout<<" q "<<o.q[j];
 if(o.hasbit)cout<<" b "<<o.bit;
 if(o.hascond)cout<<" g "<<o.cond;
 cout<<"\n";
}
int main(int argc,char**argv){
 assert(argc==2);Kmb k;k.load(argv[1]);assert(k.nq==900&&k.nops==132046043);
 vector<u64> last(k.nb,~u64(0)),first(k.nb,~u64(0)),n(k.nb);
 vector<int> kind(k.nb,-1);vector<Rec> scopes;deque<Rec> tail;
 set<u32> pub;for(auto &[name,v]:k.regs)if(name[0]=='E')for(auto x:v)pub.insert(x&0x7fffffff);
 set<u32> rootguards;vector<pair<u32,u64>> guardSites;u64 cells=0,publicwrites=0,bops=0;
 KDec d(k);KOp o;
 while(d.next(o)){
  u64 i=d.i-1;int op=o.base;
  bool write=op==OP_BS0||op==OP_BS1||op==OP_BINV||op==OP_HMR;
  if(i==FIRST){cout<<"ROOT_ENTRY "<<scopes.size()<<"\n";for(auto r:tail)emit("ENTRY",r);}
  if(i>=FIRST&&i<LAST&&op==OP_CCZ&&scopes.size()==1){
   u32 g=scopes.back().o.cond&0x7fffffff;cells++;
   if(rootguards.insert(g).second){
    guardSites.push_back({g,last[g]});
    if(rootguards.size()<=20){
     cout<<"GUARD "<<g<<" at "<<i<<" push "<<scopes.back().i<<" first "<<first[g]<<" last "<<last[g]<<" kind "<<kind[g]<<" writes "<<n[g]<<" public "<<pub.count(g)<<"\n";
     for(auto r:tail)if(r.i+40>scopes.back().i&&r.i<scopes.back().i+5)emit("GUARD_PRE",r);
    }
   }
  }
  if(write){
   assert(o.bit<k.nb);if(first[o.bit]==~u64(0))first[o.bit]=i;last[o.bit]=i;kind[o.bit]=op;n[o.bit]++;bops++;
   if(pub.count(o.bit))publicwrites++;
  }
  if(op==OP_POP){
   if(o.hascond)scopes.push_back({i,o,(int)scopes.size()});
   else{assert(!scopes.empty());scopes.pop_back();}
  }
  tail.push_back({i,o,(int)scopes.size()});if(tail.size()>160)tail.pop_front();
 }
 assert(scopes.empty());
 cout<<"GUARD_SUMMARY cells "<<cells<<" distinct "<<rootguards.size()<<" publicwrites "<<publicwrites<<" classical_writes "<<bops<<"\n";
 for(size_t j=0;j<min<size_t>(guardSites.size(),8);j++){
  u64 at=guardSites[j].second;if(at==~u64(0))continue;
  KDec e(k);vector<Rec> st;
  while(e.next(o)){
   u64 i=e.i-1;if(i>at+25)break;
   if(i+80>=at)emit("LAST_WRITE",Rec{i,o,(int)st.size()});
   if(o.base==OP_POP){if(o.hascond)st.push_back({i,o,(int)st.size()});else st.pop_back();}
  }
 }
}
