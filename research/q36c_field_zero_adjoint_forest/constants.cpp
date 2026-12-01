// SPDX-License-Identifier: Apache-2.0
// Exact path-conservative constants at the field-product/phase seams.
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
int main(int ac,char**av){
 assert(ac==2);Kmb k;k.load(av[1]);assert(k.nq==900&&k.nops==132046043);
 set<u64> cuts={117278019,117282297,117282547,123187327,123191580,123191830};
 using S=array<u8,900>;S q{};vector<S> stack;
 for(auto&[n,v]:k.regs)if(!n.empty()&&n[0]=='S')for(u32 w:v)q[w&0x7fffffff]=2;
 auto meet=[](u8 a,u8 b)->u8{return a==b?a:2;};
 auto bx=[](u8 a,u8 b)->u8{return a<2&&b<2?a^b:2;};
 auto mul=[](u8 a,u8 b)->u8{return !a||!b?0:(a==1&&b==1?1:2);};
 KDec d(k);KOp o;
 while(d.next(o)){
  u64 i=d.i-1;
  if(cuts.count(i)){
   cout<<"CONSTANTS "<<i<<" depth "<<stack.size()<<" ";
   for(u8 v:q)cout<<int(v);cout<<"\n"<<flush;
  }
  if(o.base==OP_POP){if(o.hascond)stack.push_back(q);else{assert(!stack.empty());for(u32 w=0;w<900;w++)q[w]=meet(q[w],stack.back()[w]);stack.pop_back();}continue;}
  auto put=[&](u32 w,u8 v){q[w]=o.hascond?meet(q[w],v):v;};
  u32 a=o.q[0],b=o.q[1],t=o.q[2];
  switch(o.base){
   case OP_X:put(a,bx(q[a],1));break;
   case OP_CX:put(b,bx(q[b],q[a]));break;
   case OP_CCX:put(t,bx(q[t],mul(q[a],q[b])));break;
   case OP_SWAP:{u8 u=q[a],v=q[b];put(a,v);put(b,u);break;}
   case OP_CSWAP:{u8 z=mul(q[a],bx(q[b],q[t]));put(b,bx(q[b],z));put(t,bx(q[t],z));break;}
   case OP_R:case OP_HMR:put(a,0);break;
   default:break;
  }
 }
 assert(stack.empty());
}
