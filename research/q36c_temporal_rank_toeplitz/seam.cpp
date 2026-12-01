// SPDX-License-Identifier: Apache-2.0
// Structural seam audit on byte-pinned q36c. No inference from sampled equality.
// An absence of these signatures is NOT proof of absence of a recurrence or PIT.
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <tuple>
#include <unordered_map>
using namespace std;
using L=u32;
struct N{L a,b;u32 leaves;};
struct Logic{
 u32 next=1;unordered_map<u64,L> memo;unordered_map<L,N> nodes;
 L fresh(){assert(next<0x7fffffff);return (next++)<<1;}
 u32 size(L a){if(a<2)return a;auto it=nodes.find(a);return it==nodes.end()?1:it->second.leaves;}
 L x(L a,L b){if(a<2)return b^a;if(b<2)return a^b;if(a==b)return 0;if(a==(b^1))return 1;return fresh();}
 L mul(L a,L b){
  if(!a||!b||a==(b^1))return 0;if(a==1||a==b)return b;if(b==1)return a;
  if(a>b)swap(a,b);u64 key=(u64(a)<<32)|b;
  auto it=memo.find(key);if(it!=memo.end())return it->second;
  u32 n=min<u32>(100000,size(a)+size(b));
  if(memo.size()>=600000){memo.clear();nodes.clear();}
  L z=fresh();memo.emplace(key,z);nodes.emplace(z,N{a,b,n});return z;
 }
 L select(L g,L a,L b){if(!g||a==b)return a;if(g==1)return b;return x(a,mul(g,x(a,b)));}
 void leaves(L a,set<L>&s){
  if(a<2)return;auto it=nodes.find(a);if(it==nodes.end()){s.insert(a);return;}
  leaves(it->second.a,s);leaves(it->second.b,s);
 }
};
struct Trip{int a,b;u32 c;u64 version;bool seed;};
struct Run{
 u64 start=0;vector<Trip> edges;
};
struct Rec{
 u64 start=0;vector<pair<int,int>> edges;
};
struct Hit{u64 start,n;int rows,cols,diag,seeds;bool toeplitz;};
int main(int ac,char**av){
 assert(ac==2);Kmb k;k.load(av[1]);assert(k.nq==900);
 vector<int> idx(k.nq,-1);int m=0;
 for(int j=0;k.regs.count("S"+to_string(j));j++){
  auto&v=k.regs["S"+to_string(j)];assert(v.size()==12);
  for(u32 x:v)idx[x&0x7fffffff]=m++;
 }
 assert(m==840);Logic A;vector<L> q(k.nq),b(k.nb),scope{1};
 vector<u64> version(k.nb);vector<bool> seed(k.nb);
 for(auto &[n,v]:k.regs)for(u32 x:v){
  u32 j=x&0x7fffffff;
  if(!n.empty()&&n[0]=='S')q[j]=A.fresh();
  if(!n.empty()&&n[0]=='E')b[j]=A.fresh();
 }
 auto guard=[&](u32 id){return b[id&0x7fffffff]^(id>>31);};
 Run t;Rec r;vector<Hit> hits;vector<tuple<int,u64,u64>> recurrence;
 u64 wide=0,wideLive=0,phaseSinks=0,hmr=0,cz=0,maxLeaf=0,wideLog=0,condRuns=0,recRuns=0,recMax=0;
 auto tflush=[&](){
  if(t.edges.size()>=32){
   condRuns++;map<int,pair<u32,u64>> d;map<pair<u32,u64>,int> inv;set<int> rows,cols;set<pair<u32,u64>> seeds;
   bool good=true;
   for(auto e:t.edges){
    int delta=e.b-e.a;auto p=make_pair(e.c,e.version);
    auto [it,f]=d.emplace(delta,p);if(!f&&it->second!=p)good=false;
    auto [j,g]=inv.emplace(p,delta);if(!g&&j->second!=delta)good=false;
    rows.insert(e.b);cols.insert(e.a);if(e.seed)seeds.insert(p);
   }
   hits.push_back({t.start,t.edges.size(),(int)rows.size(),(int)cols.size(),(int)d.size(),(int)seeds.size(),good});
  }
  t.edges.clear();
 };
 auto rflush=[&](){
  if(r.edges.size()>=48){
   recRuns++;map<int,vector<tuple<int,int,int>>> by;
   for(auto [a,b]:r.edges)by[b/12].emplace_back(a/12-b/12,a%12,b%12);
   map<vector<tuple<int,int,int>>,vector<int>> patterns;
   for(auto &[j,v]:by){sort(v.begin(),v.end());patterns[v].push_back(j);}
   for(auto &[pat,words]:patterns)if(pat.size()>=12&&words.size()>=3){
    recMax=max<u64>(recMax,words.size());
    recurrence.emplace_back(words.size(),r.start,r.edges.size());
    if(recurrence.size()<=50)cout<<"RECURRENCE_SIGNATURE start "<<r.start<<" run "<<r.edges.size()<<" repeated_words "<<words.size()<<" word_cx "<<pat.size()<<" first "<<words.front()<<" last "<<words.back()<<"\n";
   }
  }
  r.edges.clear();
 };
 KDec d(k);KOp o;
 while(d.next(o)){
  u64 i=d.i-1;int op=o.base;u32 a=o.q[0],z=o.q[1],w=o.q[2];
  bool ss=op==OP_CX&&idx[a]>=0&&idx[z]>=0;
  if(ss&&o.hascond){
   if(t.edges.empty())t.start=i;
   u32 c=o.cond&0x7fffffff;t.edges.push_back({idx[a],idx[z],o.cond,version[c],seed[c]});
  }else tflush();
  if(ss&&!o.hascond&&idx[a]/12!=idx[z]/12){
   if(r.edges.empty())r.start=i;
   r.edges.emplace_back(idx[a],idx[z]);
  }else rflush();
  if(op==OP_POP){if(o.hascond)scope.push_back(A.mul(scope.back(),guard(o.cond)));else{assert(scope.size()>1);scope.pop_back();}continue;}
  L g=scope.back();if(o.hascond)g=A.mul(g,guard(o.cond));
  if(op==OP_HMR){hmr++;version[o.bit]=i+1;seed[o.bit]=(q[a]==0&&g==1);}
  if(op==OP_BS0||op==OP_BS1||op==OP_BINV){version[o.bit]=i+1;seed[o.bit]=false;}
  if(!g)continue;
  if(op==OP_Z||op==OP_CZ||op==OP_CCZ){
   phaseSinks++;cz+=op==OP_CCZ;L p=1;
   for(int j=0;j<o.nq;j++)p=A.mul(p,q[o.q[j]]);
   if(A.size(p)>=16){
    set<L> ls;A.leaves(p,ls);maxLeaf=max<u64>(maxLeaf,ls.size());
    if(ls.size()>=16){
     wide++;set<L> live;for(L v:q){live.insert(v);live.insert(v^1);}
     size_t l=0;for(L v:ls)l+=live.count(v);if(l==ls.size())wideLive++;
     if(wideLog++<100)cout<<"WIDE_PHASE_CONE at "<<i<<" opcode "<<op<<" literals "<<ls.size()<<" live "<<l<<" depth "<<scope.size()-1<<"\n";
    }
   }
  }
  switch(op){
   case OP_X:q[a]=A.x(q[a],g);break;
   case OP_CX:q[z]=A.x(q[z],A.mul(g,q[a]));break;
   case OP_CCX:q[w]=A.x(q[w],A.mul(g,A.mul(q[a],q[z])));break;
   case OP_SWAP:{L v=q[a];q[a]=A.select(g,q[a],q[z]);q[z]=A.select(g,q[z],v);break;}
   case OP_CSWAP:{L v=A.mul(A.mul(g,q[a]),A.x(q[z],q[w]));q[z]=A.x(q[z],v);q[w]=A.x(q[w],v);break;}
   case OP_R:q[a]=A.select(g,q[a],0);break;
   case OP_HMR:q[a]=A.select(g,q[a],0);b[o.bit]=A.select(g,b[o.bit],A.fresh());break;
   case OP_BS0:b[o.bit]=A.select(g,b[o.bit],0);break;
   case OP_BS1:b[o.bit]=A.select(g,b[o.bit],1);break;
   case OP_BINV:b[o.bit]=A.x(b[o.bit],g);break;
   case OP_Z:case OP_CZ:case OP_CCZ:case OP_NEG:break;
   default:abort();
  }
 }
 tflush();rflush();assert(scope.size()==1);
 sort(hits.begin(),hits.end(),[](auto&a,auto&b){return a.n>b.n;});
 size_t toe=0,large=0;
 for(auto &h:hits)if(h.toeplitz&&h.rows>=4&&h.cols>=4&&h.diag>=4){toe++;if(h.n>=256)large++;}
 for(size_t i=0;i<min<size_t>(hits.size(),30);i++){
  auto h=hits[i];cout<<"CONDITIONED_CX_RUN start "<<h.start<<" length "<<h.n<<" rows "<<h.rows<<" cols "<<h.cols<<" diagonals "<<h.diag<<" clean_seed_versions "<<h.seeds<<" diagonal_pattern "<<h.toeplitz<<"\n";
 }
 cout<<"SEAM_AUDIT ops "<<k.nops<<" phase_sinks "<<phaseSinks<<" CCZ "<<cz<<" HMR "<<hmr<<" wide_phase_cones "<<wide<<" all_literals_live "<<wideLive<<" largest_cone "<<maxLeaf<<" conditioned_cx_runs "<<condRuns<<" toeplitz_signatures "<<toe<<" large_toeplitz_signatures "<<large<<" recurrence_runs "<<recRuns<<" recurrence_signatures "<<recurrence.size()<<" maximum_repeated_words "<<recMax<<"\n";
}
