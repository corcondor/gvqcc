// SPDX-License-Identifier: Apache-2.0
// Exact measurement-frontier transport with an affine relabeling of HMR coins.
// Original q36c circuit attribution and Apache-2.0 NOTICE retained.
#define main rank_original_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <array>
#include <set>
#include <tuple>
using namespace std;
constexpr u64 FIRST=99737808,LAST=104715296,INF=~u64(0);
struct Item{u64 i;KOp o;};
struct Candidate{
 u32 q=0,bit=0;u64 start=0,end=INF,paid=0,z=0;bool bad=false;
 vector<Item> ops;
};
struct Use{u64 i;u32 q;};
struct Slot{
 u64 lastBad=0,anchor=INF,paid=0,z=0;vector<Item> ops;
 void reset(u64 i){lastBad=i+1;anchor=INF;paid=z=0;ops.clear();}
};
bool touches(const KOp&o,u32 q){for(int j=0;j<o.nq;j++)if(o.q[j]==q)return true;return false;}
bool allowedSingle(const KOp&o,u32 q){
 switch(o.base){
 case OP_X:case OP_Z:return o.q[0]==q;
 case OP_CX:return o.q[1]==q&&o.q[0]!=q;
 case OP_CCX:return o.q[2]==q&&o.q[0]!=q&&o.q[1]!=q;
 default:return false;
 }
}
bool allowedRoot(const KOp&o,u32 q){
 return allowedSingle(o,q)||o.base==OP_CX||o.base==OP_SWAP;
}
struct Frontier{
 Kmb&k;Opt writer;
 array<bool,900> untouched;array<Candidate,900> root;
 vector<Candidate> singles,selected;
 map<u64,vector<KOp>> before;
 map<u64,u64> earlykey; // new measurement location -> parent op, handled per entry
 map<u64,vector<u64>> beforekeys;
 map<u64,pair<u64,u32>> captures; // original op -> (parent key, scratch bit)
 map<u64,u32> captIndex;
 u64 cut=0,rootEnd=0,rootPaid=0,singlePaid=0,singleZ=0,rootZ=0;
 Frontier(Kmb&kk):k(kk),writer(kk,false,64){untouched.fill(true);}
 void findCut(){
  KDec d(k);KOp o;int depth=0;u64 outer=0;
  while(d.next(o)){
   u64 i=d.i-1;if(i==FIRST){cut=depth?outer:i;break;}
   if(o.base==OP_POP){
    if(o.hascond){if(!depth)outer=i;depth++;}
    else{assert(depth);depth--;}
   }
  }
  assert(cut<=FIRST);
  KDec e(k);while(e.next(o)){
   u64 i=e.i-1;if(i<cut)continue;if(i>=LAST)break;
   for(int j=0;j<o.nq;j++)untouched[o.q[j]]=false;
  }
  cout<<"FRONTIER_CUT "<<cut<<" to "<<LAST<<"\n";
 }
 void collect(){
  findCut();
  for(u32 j=0;j<900;j++){root[j].q=j;root[j].start=cut;root[j].bad=!untouched[j];}
  array<Slot,900> s;
  KDec d(k);KOp o;int depth=0;u64 outer=0;
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;
   if(op==OP_POP){
    if(o.hascond){if(!depth)outer=i;depth++;}
    else{assert(depth);depth--;}
    continue;
   }
   // All wire accesses, including phase, are tracked.
   for(int j=0;j<o.nq;j++){
    u32 q=o.q[j];assert(q<900);
    bool duplicate=false;for(int l=0;l<j;l++)duplicate|=o.q[l]==q;
    if(duplicate)continue;
    if(i>=LAST&&!root[q].bad&&root[q].end==INF){
     auto &c=root[q];
     if(op==OP_HMR&&o.q[0]==q&&!depth&&!o.hascond){
      c.end=i;c.bit=o.bit;
     }else if(allowedRoot(o,q)){
      if(c.ops.size()>100000)c.bad=true;
      else{c.ops.push_back({i,o});c.paid+=op==OP_CCX;c.z+=op==OP_Z;}
     }else{c.bad=true;cout<<"ROOT_BARRIER "<<q<<" "<<i<<" op "<<op<<" depth "<<depth<<" direct "<<o.hascond<<"\n";}
    }
    auto &v=s[q];
    if(op==OP_HMR&&o.q[0]==q){
     if(!depth&&!o.hascond&&v.anchor!=INF&&v.paid>0&&i>v.anchor){
      Candidate c;c.q=q;c.start=v.anchor;c.end=i;c.bit=o.bit;c.paid=v.paid;c.z=v.z;c.ops=move(v.ops);
      singles.push_back(move(c));
     }
     v.reset(i);continue;
    }
    if(!allowedSingle(o,q)){v.reset(i);continue;}
    if(v.ops.size()>8192){v.reset(i);continue;}
    if(v.anchor==INF){
     u64 a=depth?outer:i;
     if(a<v.lastBad){v.reset(i);continue;}
     v.anchor=a;
    }
    v.ops.push_back({i,o});v.paid+=op==OP_CCX;v.z+=op==OP_Z;
   }
  }
  assert(depth==0);
  array<bool,900> active{};
  for(u32 j=0;j<900;j++)active[j]=!root[j].bad&&root[j].end!=INF;
  // Outgoing data use is legal only inside the simultaneously eliminated
  // linear subspace, and only before the destination's own HMR.
  bool changed=true;
  while(changed){
   changed=false;
   for(u32 j=0;j<900;j++)if(active[j]){
    for(auto &a:root[j].ops){
     auto o=a.o;u32 other=900;
     if(o.base==OP_CX&&o.q[0]==j)other=o.q[1];
     else if(o.base==OP_SWAP)other=o.q[0]==j?o.q[1]:o.q[0];
     if(other<900&&(!active[other]||root[other].end<=a.i)){
      active[j]=false;changed=true;break;
     }
    }
   }
  }
  for(u32 j=0;j<900;j++)if(untouched[j]){
   cout<<"ROOT_HOST "<<j<<" selected "<<active[j]<<" end "<<root[j].end<<" updates "<<root[j].ops.size()<<" paid "<<root[j].paid<<" z "<<root[j].z<<"\n";
   if(active[j]){
    selected.push_back(root[j]);rootEnd=max(rootEnd,root[j].end);
    rootPaid+=root[j].paid;rootZ+=root[j].z;
   }
  }
  size_t nr=selected.size();
  // Weighted interval schedule for additional, non-overlapping single-wire
  // frontiers. This avoids conflicting edits without assuming commutation.
  vector<Candidate> v;
  for(auto &c:singles)if(!nr||c.end<cut||c.start>rootEnd)v.push_back(move(c));
  sort(v.begin(),v.end(),[](auto&a,auto&b){return tie(a.end,a.start,a.q)<tie(b.end,b.start,b.q);});
  vector<u64> ends;for(auto&c:v)ends.push_back(c.end);
  vector<u64> dp(v.size()+1);vector<size_t> prev(v.size()+1);vector<bool> take(v.size()+1);
  for(size_t j=1;j<=v.size();j++){
   auto&c=v[j-1];size_t p=lower_bound(ends.begin(),ends.begin()+j-1,c.start)-ends.begin();
   u64 gain=dp[p]+c.paid;
   if(gain>dp[j-1]){dp[j]=gain;prev[j]=p;take[j]=true;}else{dp[j]=dp[j-1];prev[j]=j-1;}
  }
  for(size_t j=v.size();j;){
   if(take[j]){auto &c=v[j-1];singlePaid+=c.paid;singleZ+=c.z;selected.push_back(move(c));}
   j=prev[j];
  }
  cout<<"FRONTIER_PLAN root_hosts "<<nr<<" root_paid "<<rootPaid<<" root_z "<<rootZ<<" root_end "<<rootEnd<<" single_candidates "<<singles.size()<<" selected_singles "<<selected.size()-nr<<" single_paid "<<singlePaid<<" single_z "<<singleZ<<"\n"<<flush;
 }
 u32 coin(u32 q)const{return k.nb+q;}
 KOp bit(int op,u32 b){return bitgate(plain(OP_BS0),op,b);}
 void under(vector<KOp>&r,KOp original,const vector<KOp>&v){
  if(original.hascond)r.push_back(withcond(plain(OP_POP),original.cond));
  r.insert(r.end(),v.begin(),v.end());
  if(original.hascond)r.push_back(plain(OP_POP));
 }
 void writeAll(const char*path,const char*mapfile,const char*coinfile){
  if(!selected.empty()){writer.scratch=900;assert(k.nb+900<((1U<<30)/1536));}
  map<u64,vector<const Candidate*>> start,finish;
  for(auto &c:selected){
   start[c.start].push_back(&c);finish[c.end].push_back(&c);
   cout<<"FRONTIER_INTERVAL "<<c.q<<" "<<c.start<<" "<<c.end<<" paid "<<c.paid<<" z "<<c.z<<"\n";
  }
  array<const Candidate*,900> active{};
  KDec d(k);KOp o;u64 emitted=0,ccx=0,phase=0,linear=0,nh=0;
  ofstream hm(mapfile,ios::binary),cm(coinfile);assert(hm&&cm);
  auto key=[&](u64 z){hm.write((char*)&z,8);nh++;};
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;u32 a=o.q[0],b=o.q[1],t=o.q[2];
   vector<KOp> r;
   auto it=start.find(i);
   if(it!=start.end()){
    for(auto c:it->second){
     assert(!active[c->q]);active[c->q]=c;
     KOp h=plain(OP_HMR,c->q);h.hasbit=true;h.bit=coin(c->q);
     r.push_back(h);key(c->end);
    }
   }
   bool affected=false;for(int j=0;j<o.nq;j++)affected|=active[o.q[j]]!=nullptr;
   if(!affected){
    r.push_back(o);if(op==OP_HMR)key(i);
   }else{
    vector<KOp> v;
    if(op==OP_HMR){
     assert(active[a]&&active[a]->end==i&&!o.hascond);
     // The original output is written at exactly its original time.
     // The independent coupled replay samples the relocated coin at this cut.
     cm<<i<<" "<<emitted+r.size()<<" "<<coin(a)<<"\n";
     v={bit(OP_BS0,o.bit),withcond(bit(OP_BINV,o.bit),coin(a))};
     active[a]=nullptr;
    }else if(op==OP_Z){
     assert(active[a]);v={bit(OP_BINV,coin(a))};phase++;
    }else if(op==OP_X){
     assert(active[a]);v={withcond(plain(OP_NEG),coin(a))};linear++;
    }else if(op==OP_CX){
     assert(active[b]);linear++;
     if(active[a])v={withcond(bit(OP_BINV,coin(a)),coin(b))};
     else v={withcond(plain(OP_Z,a),coin(b))};
    }else if(op==OP_CCX){
     assert(active[t]&&!active[a]&&!active[b]);ccx++;
     v={withcond(plain(OP_CZ,a,b),coin(t))};
    }else if(op==OP_SWAP){
     assert(active[a]&&active[b]);linear++;
     v={withcond(bit(OP_BINV,coin(a)),coin(b)),withcond(bit(OP_BINV,coin(b)),coin(a)),withcond(bit(OP_BINV,coin(a)),coin(b))};
    }else abort();
    under(r,o,v);
   }
   if(affected||it!=start.end())writer.patches.emplace(i,r);
   emitted+=r.size();
  }
  for(auto p:active)assert(!p);
  assert(ccx==rootPaid+singlePaid);
  cout<<"FRONTIER_EMIT CCX_removed "<<ccx<<" Z_absorbed "<<phase<<" affine_updates "<<linear<<" HMR_count "<<nh<<" emitted_ops "<<emitted<<"\n"<<flush;
  hm.close();cm.close();writer.write(path);
 }
};
int main(int ac,char**av){assert(ac==5);Kmb k;k.load(av[1]);assert(k.nq==900&&k.nops==132046043);Frontier f(k);f.collect();f.writeAll(av[2],av[3],av[4]);}
