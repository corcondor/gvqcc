// SPDX-License-Identifier: Apache-2.0
// Exact stable-cut paid-gate batching, no sampled predicates.
// Upstream Syed Asad Ali, Atakan Aldemir, Tony Li, Team ThemBones, Konrad.
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <tuple>
#include <deque>
#include <set>
using namespace std;
using G=vector<pair<u32,u64>>;
using V=pair<u32,u64>;
using Tri=array<V,3>;
using Pair=array<V,2>;
using Patch=map<u64,vector<KOp>>;
struct Rec {u64 i; KOp op; G g; array<V,3> v; size_t depth;};
KOp gate(KOp o,int k,u32 a=0,u32 b=0,u32 c=0){
 o.base=k;o.op=k|(o.hascond?128:0);o.nq=(k>>4)&3;o.q[0]=a;o.q[1]=b;o.q[2]=c;o.bit=0;o.hasbit=false;return o;
}
KOp plain(int k,u32 a=0,u32 b=0,u32 c=0){KOp x{};return gate(x,k,a,b,c);}
KOp bitgate(KOp o,int k,u32 bit){o=gate(o,k);o.op=k|(o.hascond?128:0);o.hasbit=true;o.bit=bit;return o;}
KOp withcond(KOp o,u32 bit){o.hascond=true;o.cond=bit;o.op=o.base|128;return o;}
struct Opt {
 Kmb &k; bool phase; vector<u64> q,b,lastRead; G stack; vector<Rec> rec;
 map<Tri,vector<size_t>> tri;
 map<pair<Pair,G>,vector<size_t>> pairs;
 vector<deque<size_t>> prior;
 Patch patches; u32 scratch=0; u64 cancel=0,factor=0,parity=0,examined=0; vector<KOp> init;
 Opt(Kmb& kk,bool ph):k(kk),phase(ph),q(k.nq),b(k.nb),lastRead(k.nq),prior(k.nq){}
 G guards(const KOp&o){G g=stack;if(o.hascond){u32 x=o.cond&0x7fffffff;assert(x<b.size());g.emplace_back(o.cond,b[x]);}sort(g.begin(),g.end());g.erase(unique(g.begin(),g.end()),g.end());return g;}
 bool stable(V x){return q[x.first]==x.second;}
 Tri triple(Rec r){auto a=r.v;sort(a.begin(),a.end());return a;}
 bool used(const Rec&r){return patches.count(r.i);}
 void erase2(const Rec&a,const Rec&z){assert(!used(a)&&!used(z));patches[a.i]={};patches[z.i]={};cancel++;cout<<"CANCEL "<<a.i<<" "<<z.i<<"\n";}
 void parity2(const Rec&a,const Rec&z){
  assert(!used(a)&&!used(z)&&z.depth==0);
  u32 t=k.nb+scratch++;assert(t<((1U<<30)/1536));
  init.push_back(bitgate(plain(OP_BS0),OP_BS0,t));
  patches[a.i]={bitgate(a.op,OP_BINV,t)};
  patches[z.i]={bitgate(z.op,OP_BINV,t),withcond(plain(z.op.base,z.op.q[0],z.op.q[1],z.op.q[2]),t),bitgate(plain(OP_BS0),OP_BS0,t)};
  parity++;cout<<"PARITY "<<a.i<<" "<<z.i<<" "<<t<<"\n";
 }
 void factor2(const Rec&a,const Rec&z,u32 other,u32 dst){
  assert(!used(a)&&!used(z)&&a.g==z.g&&other!=dst);
  auto cx=gate(z.op,OP_CX,other,dst);
  patches[a.i]={};patches[z.i]={cx,z.op,cx};factor++;cout<<"FACTOR "<<a.i<<" "<<z.i<<" "<<other<<" "<<dst<<"\n";
 }
 void phase_search(Rec z){
  auto key=triple(z);auto &old=tri[key];
  for(auto it=old.rbegin();it!=old.rend();++it){auto&a=rec[*it];if(used(a))continue;examined++;if(a.g==z.g){erase2(a,z);return;}}
  for(auto it=old.rbegin();it!=old.rend();++it){auto&a=rec[*it];if(used(a))continue;examined++;if(z.depth==0){parity2(a,z);return;}}
  for(int j=0;j<3;j++){
   Pair p{z.v[(j+1)%3],z.v[(j+2)%3]};sort(p.begin(),p.end());
   auto it=pairs.find({p,z.g});if(it==pairs.end())continue;
   for(auto id=it->second.rbegin();id!=it->second.rend();++id){auto&a=rec[*id];if(used(a))continue;examined++;
    V x{};bool found=false;for(V v:a.v)if(v!=p[0]&&v!=p[1]){x=v;found=true;break;}
    if(found&&x.first!=z.v[j].first&&stable(x)){factor2(a,z,x.first,z.v[j].first);return;}
   }
  }
  size_t id=rec.size();rec.push_back(z);old.push_back(id);
  for(int j=0;j<3;j++){Pair p{z.v[(j+1)%3],z.v[(j+2)%3]};sort(p.begin(),p.end());pairs[{p,z.g}].push_back(id);}
 }
 void data_search(Rec z){
  u32 t=z.op.q[2];auto &old=prior[t];while(!old.empty()&&rec[old.front()].i+1<=lastRead[t])old.pop_front();
  for(auto id=old.rbegin();id!=old.rend();++id){auto&a=rec[*id];if(used(a)||!stable(a.v[0])||!stable(a.v[1]))continue;examined++;
   bool same=(a.v[0]==z.v[0]&&a.v[1]==z.v[1])||(a.v[0]==z.v[1]&&a.v[1]==z.v[0]);
   if(same){if(a.g==z.g){erase2(a,z);return;}if(z.depth==0){parity2(a,z);return;}continue;}
   if(a.g!=z.g)continue;
   for(int x=0;x<2;x++)for(int y=0;y<2;y++)if(a.v[x]==z.v[y]&&a.v[1-x].first!=z.v[1-y].first){factor2(a,z,a.v[1-x].first,z.v[1-y].first);return;}
  }
  old.push_back(rec.size());rec.push_back(z);if(old.size()>128)old.pop_front();
 }
 void scan(){
  KDec d(k);KOp o;u64 ccx=0,ccz=0,hmr=0,paid=0;
  auto rd=[&](u32 w,u64 i){assert(w<q.size());lastRead[w]=i+1;};
  auto wr=[&](u32 w,u64 i){assert(w<q.size());q[w]=i+1;};
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;u32 a=o.q[0],c=o.q[1],t=o.q[2];
   if(op==OP_POP){if(o.hascond){u32 x=o.cond&0x7fffffff;assert(x<b.size());stack.emplace_back(o.cond,b[x]);}else{assert(!stack.empty());stack.pop_back();}continue;}
   if(op==OP_CCZ||op==OP_CCX||op==OP_CSWAP)paid++;
   if(op==OP_CCZ)ccz++;if(op==OP_CCX)ccx++;if(op==OP_HMR)hmr++;
   if((phase&&op==OP_CCZ)||(!phase&&op==OP_CCX)){
     assert(a!=c&&a!=t&&c!=t);Rec z{i,o,guards(o),{V{a,q[a]},V{c,q[c]},V{t,q[t]}},stack.size()};
     if(phase)phase_search(z);else data_search(z);
   }
   switch(op){
    case OP_NEG:break;
    case OP_Z:rd(a,i);break;
    case OP_CZ:rd(a,i);rd(c,i);break;
    case OP_CCZ:rd(a,i);rd(c,i);rd(t,i);break;
    case OP_X:wr(a,i);break;
    case OP_CX:rd(a,i);wr(c,i);break;
    case OP_CCX:rd(a,i);rd(c,i);wr(t,i);break;
    case OP_R:rd(a,i);wr(a,i);break;
    case OP_SWAP:rd(a,i);rd(c,i);wr(a,i);wr(c,i);break;
    case OP_CSWAP:rd(a,i);rd(c,i);rd(t,i);wr(c,i);wr(t,i);break;
    case OP_HMR:rd(a,i);wr(a,i);assert(o.bit<b.size());b[o.bit]=i+1;break;
    case OP_BS0:case OP_BS1:case OP_BINV:assert(o.bit<b.size());b[o.bit]=i+1;break;
    default:cerr<<"unsupported "<<op<<"\n";exit(3);
   }
  }
  assert(stack.empty());
  cout<<"SCAN mode "<<(phase?"phase":"data")<<" ops "<<k.nops<<" CCX "<<ccx<<" CCZ "<<ccz<<" HMR "<<hmr<<" paid "<<paid<<" candidate_tests "<<examined<<" cancel_pairs "<<cancel<<" parity_pairs "<<parity<<" factor_pairs "<<factor<<" static_saved "<<2*cancel+parity+factor<<" scratch_bits "<<scratch<<"\n"<<flush;
 }
 void write(const char*path){
  vector<u8> s1;array<vector<u32>,10>s;s1.reserve(k.nops+init.size());for(int j=2;j<=9;j++)s[j].reserve(k.len[j]/4);
  auto emit=[&](const KOp&o){s1.push_back(o.op);if(o.nq==3){s[2].push_back(o.q[0]);s[3].push_back(o.q[1]);s[4].push_back(o.q[2]);}else if(o.nq==2){s[5].push_back(o.q[0]);s[6].push_back(o.q[1]);}else if(o.nq==1)s[7].push_back(o.q[0]);if(o.hasbit)s[8].push_back(o.bit);if(o.hascond)s[9].push_back(o.cond);};
  for(auto o:init)emit(o);
  KDec d(k);KOp o;while(d.next(o)){auto it=patches.find(d.i-1);if(it==patches.end())emit(o);else for(auto x:it->second)emit(x);}
  ofstream f(path,ios::binary);assert(f);u8 h[104];memcpy(h,k.d.data(),104);u32 nb=k.nb+scratch;memcpy(h+24,&nb,4);
  u64 h9[9];memcpy(h9,h+32,72);assert(h9[6]==0&&h9[7]==0&&h9[8]==0);h9[0]=s1.size();h9[1]=s[2].size();h9[2]=s[5].size();h9[3]=s[7].size();h9[4]=s[8].size();h9[5]=s[9].size();memcpy(h+32,h9,72);f.write((char*)h,104);
  auto sec=[&](u64 t,const char*p,u64 n){f.write((char*)&t,8);f.write((char*)&n,8);if(n)f.write(p,n);};size_t pos=104;vector<pair<size_t,size_t>>tail;
  while(pos+16<=k.d.size()){u64 a[2];memcpy(a,&k.d[pos],16);if(a[0]==0)f.write((char*)&k.d[pos],16+a[1]);else if(a[0]>=10)tail.push_back({pos,16+a[1]});pos+=16+a[1];}
  assert(pos==k.d.size());sec(1,(char*)s1.data(),s1.size());for(int j=2;j<=9;j++)sec(j,(char*)s[j].data(),s[j].size()*4);for(auto [p,n]:tail)f.write((char*)&k.d[p],n);assert(f.good());
  cout<<"WROTE "<<path<<" ops "<<s1.size()<<" Q "<<k.nq<<" bits "<<nb<<"\n"<<flush;
 }
};
int main(int n,char**v){assert(n==4);Kmb k;k.load(v[1]);assert(k.nq==900);string mode=v[3];assert(mode=="phase"||mode=="data");Opt o(k,mode=="phase");o.scan();o.write(v[2]);}
