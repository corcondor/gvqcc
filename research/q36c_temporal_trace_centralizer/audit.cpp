// SPDX-License-Identifier: Apache-2.0
// Inspect the physical q36c root-phase cells and their cross-time storage budget.
// No fitted equivalence is assumed; this is the prerequisite for trace-code sharing.
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <tuple>
#include <unordered_map>
#include <deque>
using namespace std;
struct Item { u64 i; KOp o; vector<u32> guards; };
struct Cell { u64 l,r,first,sink;u32 a,b,t;vector<u32> g; };
static bool phase(u8 op){return op==OP_Z||op==OP_CZ||op==OP_CCZ||op==OP_NEG;}
static string qs(const KOp&o){
 string s;for(int i=0;i<o.nq;i++)s+=" "+to_string(o.q[i]);
 if(o.hasbit)s+=" bit "+to_string(o.bit);
 if(o.hascond)s+=" guard "+to_string(o.cond);
 return s;
}
int main(int ac,char**av){
 assert(ac==2);Kmb k;k.load(av[1]);assert(k.nq==900&&k.nops==132046043);
 vector<Cell> cells;vector<Item> run;vector<u32> scope;
 map<tuple<int,int,int>,u64> hist;
 auto flush=[&](){
  int ccx=0,ccz=0,hmr=0;u64 first=0,sink=0;
  u32 a=0,b=0,t=0;vector<u32> g;
  for(auto&x:run){auto&o=x.o;if(o.base==OP_CCX){if(!ccx){first=x.i;a=o.q[0];b=o.q[1];t=o.q[2];g=x.guards;if(o.hascond)g.push_back(o.cond);}ccx++;}
   if(o.base==OP_CCZ){ccz++;sink=x.i;}if(o.base==OP_HMR)hmr++;
  }
  if(ccz&&hmr&&ccx+ccz>=2){hist[{ccx,ccz,hmr}]++;}
  if(ccx==10&&ccz==1&&hmr>=9&&hmr<=11){
   cells.push_back({run.front().i,run.back().i+1,first,sink,a,b,t,g});
   if(cells.size()<=3){cout<<"CELL_EXAMPLE "<<cells.size()<<" "<<run.front().i<<" "<<run.back().i+1<<"\n";for(auto&x:run){
    cout<<"OP "<<x.i<<" "<<int(x.o.base)<<qs(x.o)<<" scopes";for(auto y:x.guards)cout<<" "<<y;cout<<"\n";
   }}
  }
  run.clear();
 };
 KDec d(k);KOp o;
 while(d.next(o)){
  u64 i=d.i-1;
  // Root evaluations are separated by CX/SWAP; preserve the enclosing guard stack.
  if(o.base==OP_CX||o.base==OP_SWAP||o.base==OP_CSWAP){if(!run.empty())flush();}
  else {
   run.push_back({i,o,scope});
   if(run.size()>4096)flush();
  }
  if(o.base==OP_POP){if(o.hascond)scope.push_back(o.cond);else{assert(!scope.empty());scope.pop_back();}}
 }
 if(!run.empty())flush();assert(scope.empty());
 for(auto&[key,n]:hist){auto[a,b,c]=key;if(n>3||a+b>=20)cout<<"PHASE_HIST "<<a<<" "<<b<<" "<<c<<" "<<n<<"\n";}
 cout<<"CELLS "<<cells.size()<<"\n";
 if(cells.empty())return 0;
 u64 lo=cells.front().l,hi=cells.back().r;
 cout<<"CELL_SPAN "<<lo<<" "<<hi<<"\n";
 map<vector<u32>,u64> guard_counts;map<u32,u64> targets;
 for(auto &c:cells){guard_counts[c.g]++;targets[c.t]++;}
 map<size_t,u64> depth_counts;
 for(auto&[g,n]:guard_counts)depth_counts[g.size()]+=n;
 for(auto [g,n]:depth_counts)cout<<"GUARD_DEPTH "<<g<<" "<<n<<"\n";
 for(auto [t,n]:targets)cout<<"TARGET "<<t<<" "<<n<<"\n";
 // Constant propagation in a path-local scope, then conservative merge.
 // 0/1 are constants, 2 denotes arbitrary. All wires read or written anywhere
 // in the interval are excluded from a continuous clean-bank allocation.
 using State=array<u8,900>;
 State q{};for(auto&[n,ids]:k.regs)if(!n.empty()&&n[0]=='S')for(u32 a:ids)q[a&0x7fffffff]=2;
 vector<State> stack;State entry{};array<u64,900> touches{},firstTouch{},lastTouch{};
 firstTouch.fill(~u64(0));
 auto merge=[](u8 x,u8 y)->u8{return x==y?x:2;};
 auto bx=[](u8 x,u8 y)->u8{return x==2||y==2?2:x^y;};
 auto mul=[](u8 x,u8 y)->u8{return !x||!y?0:(x==1&&y==1?1:2);};
 size_t ci=0;u64 cleanTarget=0,properGuard=0;
 KDec e(k);
 while(e.next(o)){
  u64 i=e.i-1;if(i==lo)entry=q;
  if(i>=lo&&i<hi)for(int j=0;j<o.nq;j++){u32 a=o.q[j];touches[a]++;firstTouch[a]=min(firstTouch[a],i);lastTouch[a]=i;}
  if(ci<cells.size()&&i==cells[ci].first){
   cleanTarget+=q[cells[ci].t]==0;properGuard+=cells[ci].g.size()<=1;
   ci++;
  }
  if(o.base==OP_POP){if(o.hascond)stack.push_back(q);else{assert(!stack.empty());for(size_t j=0;j<q.size();j++)q[j]=merge(q[j],stack.back()[j]);stack.pop_back();}continue;}
  auto set=[&](u32 a,u8 v){q[a]=o.hascond?merge(q[a],v):v;};
  u32 a=o.q[0],b=o.q[1],t=o.q[2];
  switch(o.base){
   case OP_X:set(a,bx(q[a],1));break;
   case OP_CX:set(b,bx(q[b],q[a]));break;
   case OP_CCX:set(t,bx(q[t],mul(q[a],q[b])));break;
   case OP_SWAP:{u8 x=q[a],y=q[b];set(a,y);set(b,x);break;}
   case OP_CSWAP:{u8 z=mul(q[a],bx(q[b],q[t]));set(b,bx(q[b],z));set(t,bx(q[t],z));break;}
   case OP_HMR:case OP_R:set(a,0);break;
   default:break;
  }
 }
 assert(ci==cells.size());
 u64 zeros=0,untouched=0;for(u32 a=0;a<900;a++)if(entry[a]==0){
  zeros++;if(!touches[a]){untouched++;cout<<"BANK "<<a<<" clean untouched\n";}
  else cout<<"CLEAN_ENTRY "<<a<<" touches "<<touches[a]<<" first "<<firstTouch[a]<<" last "<<lastTouch[a]<<"\n";
 }
 cout<<"HOST_AUDIT clean_entry "<<zeros<<" clean_untouched "<<untouched<<" clean_first_targets "<<cleanTarget<<" simple_guard "<<properGuard<<"\n";
}
