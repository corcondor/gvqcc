// SPDX-License-Identifier: Apache-2.0
// Exact adjoint pullback of an existing HMR through its target-only XOR interval.
// Original q36c donor: Syed Asad Ali, Atakan Aldemir, Team ThemBones, Tony Li, Konrad.
#define main previous_rank_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <queue>
struct U {u64 i;KOp o;};
struct Chain{u64 anchor=0,last=0;vector<U> u;u64 paid=0;};
struct Move{u64 anchor,end;KOp hmr;vector<U> u;u32 bit=0;u64 paid;};
struct Pullback{
 Kmb&k;Opt writer;vector<Chain> chain;vector<Move> moves;
 vector<u32> pub;
 u64 scanned=0,original_hmr=0,original_ccx=0,removed=0,uncond=0,converted_cx=0,converted_x=0;
 int depth=0;u64 outer=0;
 Pullback(Kmb&kk):k(kk),writer(kk,false,32),chain(k.nq){}
 void clear(u32 q,u64 i){auto&c=chain[q];c.u.clear();c.paid=0;c.last=i+1;}
 void update(u32 q,u64 i,KOp o){
  auto&c=chain[q];
  if(c.u.size()>=8192){c.u.clear();c.paid=0;}
  if(c.u.empty()){
   if(depth&&c.last>outer){c.last=i+1;return;}
   c.anchor=depth?outer:i;
  }
  c.u.push_back({i,o});c.paid+=o.base==OP_CCX;c.last=i+1;
 }
 void scan(){
  KDec d(k);KOp o;
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;u32 a=o.q[0],b=o.q[1],t=o.q[2];
   if(op==OP_POP){
    if(o.hascond){if(!depth)outer=i;depth++;}
    else{assert(depth>0);depth--;}
    continue;
   }
   if(op==OP_HMR){
    original_hmr++;auto&c=chain[a];
    if(!depth&&!o.hascond&&c.paid){
     assert(!c.u.empty()&&c.anchor<=c.u.front().i&&c.u.back().i<i);
     moves.push_back({c.anchor,i,o,move(c.u),0,c.paid});
     removed+=c.paid;
    }
    clear(a,i);continue;
   }
   switch(op){
    case OP_X:update(a,i,o);break;
    case OP_CX:assert(a!=b);clear(a,i);update(b,i,o);break;
    case OP_CCX:assert(a!=b&&a!=t&&b!=t);original_ccx++;clear(a,i);clear(b,i);update(t,i,o);break;
    case OP_Z:case OP_R:clear(a,i);break;
    case OP_CZ:case OP_SWAP:clear(a,i);clear(b,i);break;
    case OP_CCZ:case OP_CSWAP:clear(a,i);clear(b,i);clear(t,i);break;
    case OP_NEG:case OP_BS0:case OP_BS1:case OP_BINV:break;
    default:abort();
   }
  }
  assert(depth==0);
  cout<<"PULLBACK_SCAN ops "<<k.nops<<" CCX "<<original_ccx<<" HMR "<<original_hmr<<" moved "<<moves.size()<<" static_paid_saved "<<removed<<"\n"<<flush;
 }
 // One fresh classical bit per overlapping lifetime, not per measurement.
 // Each bit is assigned by its unconditional HMR before any read.
 void assign(){
  sort(moves.begin(),moves.end(),[](auto&a,auto&b){return tie(a.anchor,a.end)<tie(b.anchor,b.end);});
  using End=pair<u64,u32>;
  priority_queue<End,vector<End>,greater<End>> live;
  priority_queue<u32,vector<u32>,greater<u32>> free;
  u32 next=k.nb;
  for(auto&m:moves){
   while(!live.empty()&&live.top().first<m.anchor){free.push(live.top().second);live.pop();}
   if(free.empty())m.bit=next++;else{m.bit=free.top();free.pop();}
   live.push({m.end,m.bit});
  }
  writer.scratch=next-k.nb;
  assert(k.nb+writer.scratch<((1U<<30)/1536));
  for(u32 j=k.nb;j<next;j++)writer.init.push_back(bitgate(plain(OP_BS0),OP_BS0,j));
  cout<<"PULLBACK_BITS "<<writer.scratch<<"\n"<<flush;
 }
 void phase(vector<KOp>&v,const U&u,u32 coin){
  auto o=u.o;
  KOp z{};
  if(o.base==OP_X){z=gate(o,OP_NEG);converted_x++;}
  else if(o.base==OP_CX){z=gate(o,OP_Z,o.q[0]);converted_cx++;}
  else if(o.base==OP_CCX)z=gate(o,OP_CZ,o.q[0],o.q[1]);
  else abort();
  // Preserve every original classical guard (including captured nested
  // conditions). Add only the fresh measurement coin as a new factor.
  if(z.hascond){
   v.push_back(withcond(plain(OP_POP),coin));v.push_back(z);v.push_back(plain(OP_POP));
  }else v.push_back(withcond(z,coin));
 }
 void save(const char*path,const char*mapfile){
  assign();
  map<u64,vector<pair<u64,KOp>>> before;
  set<u64> moved;
  for(auto &m:moves){
   assert(moved.insert(m.end).second);
   auto h=m.hmr;h.bit=m.bit;assert(!h.hascond&&h.base==OP_HMR&&h.hasbit);
   before[m.anchor].push_back({m.end,h});
   for(auto&u:m.u){
    vector<KOp> v;phase(v,u,m.bit);
    assert(writer.patches.emplace(u.i,move(v)).second);
   }
   // Write the old public/private coin at exactly its old time; any earlier
   // use of that classical address observes the old value, as before.
   vector<KOp> v{bitgate(plain(OP_BS0),OP_BS0,m.hmr.bit),
     withcond(bitgate(plain(OP_BINV),OP_BINV,m.hmr.bit),m.bit)};
   assert(writer.patches.emplace(m.end,move(v)).second);
   cout<<"PULLBACK "<<m.anchor<<" "<<m.end<<" q "<<m.hmr.q[0]<<" paid "<<m.paid<<" updates "<<m.u.size()<<" coin "<<m.bit<<"\n";
  }
  // Exact mapping of moved and untouched measurements, not just their ordinal.
  ofstream mapout(mapfile,ios::binary);assert(mapout);KDec d(k);KOp o;u64 nh=0;
  while(d.next(o)){
   u64 i=d.i-1;auto b=before.find(i);
   if(b!=before.end()){
    vector<KOp> v;
    for(auto&[j,h]:b->second){mapout.write((char*)&j,8);nh++;v.push_back(h);}
    auto p=writer.patches.find(i);
    if(p==writer.patches.end())v.push_back(o);
    else v.insert(v.end(),p->second.begin(),p->second.end());
    writer.patches[i]=move(v);
   }
   if(o.base==OP_HMR&&!moved.count(i)){mapout.write((char*)&i,8);nh++;}
  }
  assert(mapout.good()&&nh==original_hmr);
  mapout.close();
  cout<<"PULLBACK_EMIT moved "<<moves.size()<<" CCX_removed "<<removed<<" CX_to_Z "<<converted_cx<<" X_to_NEG "<<converted_x<<" HMR_count "<<nh<<" extra_bits "<<writer.scratch<<"\n"<<flush;
  writer.write(path);
 }
};
int main(int argc,char**argv){
 assert(argc==4);Kmb k;k.load(argv[1]);assert(k.nq==900);
 Pullback p(k);p.scan();p.save(argv[2],argv[3]);
}
