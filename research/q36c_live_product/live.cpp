// SPDX-License-Identifier: Apache-2.0
// Exact live-product reuse; inherited KMB writer and Boolean abstraction.
// The pinned parent circuit retains its original authors and Apache-2.0 NOTICE.
#define main previous_rank_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <cstdint>
struct FH {
 size_t operator()(const F& v)const {
  size_t h=0xcbf29ce484222325ULL;
  for(auto x:v)h=(h^x)*1099511628211ULL;
  return h;
 }
};
// Every ID denotes one exact Boolean function. Forgetting its factorization
// only loses proofs; neither hashing nor sampling is used to prove equality.
struct Poly:Algebra{
 unordered_map<F,u32,FH> mono;
 unordered_map<u32,F> factors;
 size_t budget;
 Poly(size_t c,size_t b):Algebra(c),budget(b){}
 u32 multerm(u32 a,u32 b){
  if(a==0||a==b)return b;
  if(b==0)return a;
  auto ai=factors.find(a),bi=factors.find(b);
  F x=ai==factors.end()?F{a}:ai->second;
  F y=bi==factors.end()?F{b}:bi->second;
  F z;set_union(x.begin(),x.end(),y.begin(),y.end(),back_inserter(z));
  if(z==x)return a;if(z==y)return b;
  // Above this degree use opaque, exact multiplication, never a guessed identity.
  if(z.size()>8)return Algebra::prod(F{a},F{b})[0];
  auto it=mono.find(z);if(it!=mono.end())return it->second;
  if(mono.size()>=150000){mono.clear();factors.clear();}
  u32 id=fresh()[0];mono.emplace(z,id);factors.emplace(id,move(z));return id;
 }
 F prod(const F&a,const F&b){
  if(a.empty()||b.empty()||a==one||b==one||a==b)return Algebra::prod(a,b);
  if(xo(a,b)==one)return zero;
  if(a.size()*b.size()>budget)return Algebra::prod(a,b);
  F v;v.reserve(a.size()*b.size());
  for(u32 x:a)for(u32 y:b)v.push_back(multerm(x,y));
  sort(v.begin(),v.end());F r;
  for(size_t i=0,j;i<v.size();i=j){for(j=i+1;j<v.size()&&v[j]==v[i];j++);if((j-i)&1)r.push_back(v[i]);}
  if(r.size()>cap)return Algebra::prod(a,b);
  return r;
 }
 F sel(const F&g,const F&a,const F&b){
  if(g.empty()||a==b)return a;if(g==one)return b;
  return add(a,prod(g,add(a,b)));
 }
};
u64 mix64(u64 x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
u64 fh(const F& f){u64 h=0;for(auto a:f)h^=mix64(a);return h;}
struct Rep{bool ok=false,constant=false;vector<u32> w;};
struct Live{
 Kmb& k;Opt writer;Poly a;
 vector<F> q,b,scope{one};vector<u64> hash;
 array<int,4096> heads;vector<int> link;
 u64 paid=0,ccx=0,ccz=0,constants=0,onewire=0,twowire=0,dead=0;
 Live(Kmb& kk,size_t cap,size_t budget):k(kk),writer(kk,false,cap),a(cap,budget),q(k.nq),b(k.nb),hash(k.nq),link(k.nq){
  for(auto &[name,ids]:k.regs)for(u32 id:ids){u32 j=id&0x7fffffff;if(!name.empty()&&name[0]=='S')set(j,a.fresh());else if(!name.empty()&&name[0]=='E')b[j]=a.fresh();}
 }
 void set(u32 w,F f){hash[w]=fh(f);q[w]=move(f);}
 F guard(u32 id){u32 j=id&0x7fffffff;assert(j<b.size());return id>>31?a.add(b[j],one):b[j];}
 Rep repr(const F& p,u32 forbidden){
  if(p==zero||p==one)return {true,p==one,{}};
  u64 h=fh(p), h1=mix64(0);
  // Hash is a filter only: exact canonical polynomial equality is mandatory.
  for(u32 i=0;i<q.size();i++)if(i!=forbidden&&!q[i].empty()){
    if(hash[i]==h&&q[i]==p)return {true,false,{i}};
    if(hash[i]==(h^h1)&&xo(q[i],one)==p)return {true,true,{i}};
  }
  heads.fill(-1);
  for(u32 i=0;i<q.size();i++)if(i!=forbidden&&!q[i].empty()&&q[i]!=one){
   auto z=hash[i]&4095;link[i]=heads[z];heads[z]=i;
  }
  for(int flip=0;flip<2;flip++){
   u64 wanted=h^(flip?h1:0);F want=flip?xo(p,one):p;
   for(u32 i=0;i<q.size();i++)if(i!=forbidden&&!q[i].empty()&&q[i]!=one){
    u64 other=wanted^hash[i];for(int j=heads[other&4095];j>=0;j=link[j])
      if((u32)j>i&&hash[j]==other&&xo(q[i],q[j])==want)return {true,bool(flip),{i,(u32)j}};
   }
  }
  return {};
 }
 vector<KOp> data(const KOp& o,const Rep& r){
  vector<KOp> v;if(r.constant)v.push_back(gate(o,OP_X,o.q[2]));
  for(auto w:r.w)v.push_back(gate(o,OP_CX,w,o.q[2]));return v;
 }
 vector<KOp> phase(const KOp& o,const Rep& r,u32 third){
  vector<KOp> v;if(r.constant)v.push_back(gate(o,OP_Z,third));
  for(auto w:r.w)v.push_back(w==third?gate(o,OP_Z,third):gate(o,OP_CZ,w,third));return v;
 }
 void record(u64 i,KOp o,const Rep& r,vector<KOp> replacement){
  assert(r.ok);assert(!writer.patches.count(i));writer.patches.emplace(i,move(replacement));
  if(o.base==OP_CCX)ccx++;else ccz++;
  if(r.w.empty())constants++;else if(r.w.size()==1)onewire++;else twowire++;
  cout<<"LIVE "<<i<<" op "<<int(o.base)<<" const "<<r.constant<<" wires";
  for(auto w:r.w)cout<<" "<<w;cout<<"\n";
 }
 void scan(){
  KDec d(k);KOp o;while(d.next(o)){
   u64 i=d.i-1;u32 x=o.q[0],y=o.q[1],t=o.q[2];int op=o.base;
   if(op==OP_POP){if(o.hascond)scope.push_back(a.prod(scope.back(),guard(o.cond)));else{assert(scope.size()>1);scope.pop_back();}continue;}
   F g=scope.back();if(o.hascond)g=a.prod(g,guard(o.cond));
   if(g.empty()){if(op==OP_CCX||op==OP_CCZ||op==OP_CSWAP)dead++;continue;}
   if(op==OP_CCX||op==OP_CCZ||op==OP_CSWAP)paid++;
   if(op==OP_CCX){
    F p=a.prod(q[x],q[y]);auto r=repr(p,t);
    if(r.ok)record(i,o,r,data(o,r));
    set(t,a.add(q[t],a.prod(g,p)));continue;
   }
   if(op==OP_CCZ){
    u32 w[3]={x,y,t};Rep best;vector<KOp> v;
    for(int j=0;j<3;j++){
     F p=a.prod(q[w[(j+1)%3]],q[w[(j+2)%3]]);auto r=repr(p,0xffffffff);
     if(r.ok){auto z=phase(o,r,w[j]);if(!best.ok||z.size()<v.size()){best=r;v=move(z);}if(v.empty())break;}
    }
    if(best.ok)record(i,o,best,move(v));continue;
   }
   switch(op){
    case OP_X:set(x,a.add(q[x],g));break;
    case OP_CX:set(y,a.add(q[y],a.prod(g,q[x])));break;
    case OP_SWAP:{F z=q[x];set(x,a.sel(g,q[x],q[y]));set(y,a.sel(g,q[y],z));break;}
    case OP_CSWAP:{F z=a.prod(a.prod(g,q[x]),a.add(q[y],q[t]));set(y,a.add(q[y],z));set(t,a.add(q[t],z));break;}
    case OP_R:set(x,a.sel(g,q[x],zero));break;
    case OP_HMR:set(x,a.sel(g,q[x],zero));b[o.bit]=a.sel(g,b[o.bit],a.fresh());break;
    case OP_BS0:b[o.bit]=a.sel(g,b[o.bit],zero);break;
    case OP_BS1:b[o.bit]=a.sel(g,b[o.bit],one);break;
    case OP_BINV:b[o.bit]=a.add(b[o.bit],g);break;
    case OP_NEG:case OP_Z:case OP_CZ:break;
    default:abort();
   }
  }
  assert(scope.size()==1);
  cout<<"LIVE_SCAN ops "<<k.nops<<" paid_live "<<paid<<" dead "<<dead<<" ccx_removed "<<ccx<<" ccz_removed "<<ccz<<" zero_or_one "<<constants<<" single "<<onewire<<" pair "<<twowire<<" atoms "<<a.next<<" overflow "<<a.overflow<<"\n"<<flush;
 }
};
int main(int ac,char**av){
 assert(ac==5);Kmb k;k.load(av[1]);assert(k.nq==900);
 Live p(k,stoul(av[3]),stoul(av[4]));p.scan();p.writer.write(av[2]);
}
