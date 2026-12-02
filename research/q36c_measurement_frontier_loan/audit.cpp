// SPDX-License-Identifier: Apache-2.0
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <array>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
struct Site{u64 lo,hi;vector<u32> clean;set<u32> bits;bool ok=true;vector<u64> entry_scope;};
int main(int ac,char**av){
 assert(ac==2);Kmb k;k.load(av[1]);assert(k.nq==900&&k.nops==132046043);
 vector<Site> sites={{115938925,115939175,{103,131,210,217,328,347}},
 {117282297,117282547,{63,112,115,179,189,243}},
 {122455701,122455964,{146,151,168,277,280,359,379}},
 {123191580,123191830,{44,78,131,163,168,328}}};
 using State=array<u8,900>;State q{};vector<State> stack;vector<u64> scopes;set<u32> pub;
 for(auto&[name,ids]:k.regs)for(auto x:ids){x&=0x7fffffff;if(name[0]=='S')q[x]=2;else if(name[0]=='E')pub.insert(x);}
 auto meet=[](u8 a,u8 b)->u8{return a==b?a:2;};
 auto bx=[](u8 a,u8 b)->u8{return a<2&&b<2?a^b:2;};
 auto mul=[](u8 a,u8 b)->u8{return !a||!b?0:(a==1&&b==1?1:2);};
 KDec d(k);KOp o;
 while(d.next(o)){
  u64 i=d.i-1;int op=o.base;u32 a=o.q[0],b=o.q[1],t=o.q[2];
  bool write=op==OP_HMR||op==OP_BS0||op==OP_BS1||op==OP_BINV;
  for(auto&z:sites){
   if(i==z.lo){z.entry_scope=scopes;for(u32 w:z.clean)if(q[w]!=0){z.ok=false;cout<<"NOT_CLEAN "<<z.lo<<" "<<w<<"\n";}cout<<"SITE "<<z.lo<<" depth "<<stack.size()<<"\n";}
   if(i>=z.lo&&i<z.hi&&write){z.bits.insert(o.bit);if(pub.count(o.bit)){z.ok=false;cout<<"PUBLIC_WRITE "<<z.lo<<" "<<o.bit<<"\n";}}
   if(i>=z.hi&&!z.bits.empty()){
    if(o.hascond&&z.bits.count(o.cond&0x7fffffff)){z.ok=false;cout<<"LIVE_COIN "<<z.lo<<" at "<<i<<" bit "<<(o.cond&0x7fffffff)<<"\n";z.bits.erase(o.cond&0x7fffffff);}
    if(write&&z.bits.count(o.bit)){
     if(op==OP_BINV){z.ok=false;cout<<"LIVE_BINV "<<z.lo<<" at "<<i<<"\n";z.bits.erase(o.bit);}
     else if(!o.hascond && scopes.size()<=z.entry_scope.size() && equal(scopes.begin(),scopes.end(),z.entry_scope.begin()))z.bits.erase(o.bit);
    }
   }
  }
  if(op==OP_POP){if(o.hascond){stack.push_back(q);scopes.push_back(i);}else{assert(!stack.empty());scopes.pop_back();for(u32 w=0;w<900;w++)q[w]=meet(q[w],stack.back()[w]);stack.pop_back();}continue;}
  auto set=[&](u32 w,u8 v){q[w]=o.hascond?meet(q[w],v):v;};
  switch(op){
   case OP_X:set(a,bx(q[a],1));break;
   case OP_CX:set(b,bx(q[b],q[a]));break;
   case OP_CCX:set(t,bx(q[t],mul(q[a],q[b])));break;
   case OP_SWAP:{u8 x=q[a],y=q[b];set(a,y);set(b,x);break;}
   case OP_CSWAP:{u8 z=mul(q[a],bx(q[b],q[t]));set(b,bx(q[b],z));set(t,bx(q[t],z));break;}
   case OP_R:case OP_HMR:set(a,0);break;
   default:break;
  }
 }
 for(auto&z:sites)cout<<(z.ok?"SAFE ":"REJECT ")<<z.lo<<" remaining_private "<<z.bits.size()<<"\n";
}
