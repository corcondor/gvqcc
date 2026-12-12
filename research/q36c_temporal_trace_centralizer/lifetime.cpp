// SPDX-License-Identifier: Apache-2.0
// Lifetime transport: a future unconditional HMR/R on an untouched history
// wire can be commuted before the whole root scan. Preserve the old classical
// write time using a private saved coin. This creates a clean bank at no paid
// cost, but is accepted only when all intermediate operations are disjoint.
#define main rank_original_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
using namespace std;
constexpr u64 FIRST=99737808,LAST=104715296;
struct Touch{u64 i=~0ULL;KOp o{};int depth=0;};
int main(int ac,char**av){
 assert(ac==4);Kmb k;k.load(av[1]);assert(k.nq==900&&k.nops==132046043);
 array<Touch,900> prior{},after{};array<bool,900> mid{};
 u64 cut=0;int depth=0;KDec d(k);KOp o;
 while(d.next(o)){
  u64 i=d.i-1;
  if(i<FIRST&&!depth)cut=i;
  for(int j=0;j<o.nq;j++){
   u32 q=o.q[j];
   if(i<FIRST)prior[q]={i,o,depth};
   else if(i<LAST)mid[q]=true;
   else if(after[q].i==~0ULL)after[q]={i,o,depth};
  }
  if(o.base==OP_POP){if(o.hascond)depth++;else{assert(depth>0);depth--;}}
 }
 assert(depth==0&&cut<FIRST);cout<<"LIFETIME_CUT "<<cut<<" to "<<LAST<<"\n";
 Opt writer(k,false,64);vector<KOp> entry;vector<u64> earlykeys;
 u64 hmr=0,rst=0,hosts=0;
 for(u32 q=0;q<900;q++)if(!mid[q]){
  auto p=prior[q],a=after[q];
  if(a.i==~0ULL){cout<<"LIFETIME_HOST "<<q<<" no_future_touch\n";continue;}
  cout<<"LIFETIME_HOST "<<q<<" prior "<<p.i<<" future "<<a.i<<" op "<<int(a.o.base)<<" operand "<<a.o.q[0]<<" depth "<<a.depth<<" condition "<<a.o.hascond<<"\n";
  // At the chosen cut the original value is still present; no intervening
  // quantum read/write including phase operations. The moved operation is
  // unconditional and starts the original host's clean lifetime.
  if(p.i!=~0ULL&&p.i>=cut)continue;
  if(a.depth||a.o.hascond||a.o.q[0]!=q)continue;
  if(a.o.base==OP_HMR){
   u32 fresh=k.nb+writer.scratch++;KOp m=a.o;m.bit=fresh;
   entry.push_back(m);earlykeys.push_back(a.i);
   writer.patches[a.i]={bitgate(plain(OP_BS0),OP_BS0,a.o.bit),withcond(bitgate(plain(OP_BINV),OP_BINV,a.o.bit),fresh)};
   hmr++;hosts++;
   cout<<"MOVED_HMR "<<q<<" "<<a.i<<" new_coin "<<fresh<<" host_restoration_required_before "<<a.i<<"\n";
  }else if(a.o.base==OP_R){
   entry.push_back(a.o);writer.patches[a.i]={};rst++;hosts++;
   cout<<"MOVED_RESET "<<q<<" "<<a.i<<"\n";
  }
 }
 cout<<"LIFETIME_RESULT released "<<hosts<<" moved_HMR "<<hmr<<" moved_R "<<rst<<" added_paid 0\n";
 if(!entry.empty()){
  // Inject early reset/HMR at cut without changing the existing cut op.
  KDec e(k);while(e.next(o))if(e.i-1==cut){entry.push_back(o);break;}
  assert(!writer.patches.count(cut));writer.patches[cut]=entry;
 }
 ofstream map(av[3],ios::binary);KDec e(k);
 while(e.next(o)){
  u64 i=e.i-1;
  if(i==cut&&!entry.empty())for(u64 z:earlykeys)map.write((char*)&z,8);
  if(o.base==OP_HMR&&!writer.patches.count(i))map.write((char*)&i,8);
  else if(o.base==OP_HMR&&i==cut&&!entry.empty())map.write((char*)&i,8);
 }
 map.close();writer.write(av[2]);
}
