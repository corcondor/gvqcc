// SPDX-License-Identifier: Apache-2.0
// Exact transported rank-one nonlinear updates, including data/phase fusion.
// Original KMB authors: Syed Asad Ali, Atakan Aldemir, Team ThemBones, Tony Li, Konrad.
#define main previous_rank_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <bitset>
#include <optional>
using B=bitset<900>;
struct Aff {B v;bool c=false;};
struct Debt {
 u64 i;KOp op;B d;array<Aff,3> f;int n;
};
B unit(u32 i){B x;x.set(i);return x;}
u32 pivot(const B&b){for(u32 i=0;i<b.size();i++)if(b[i])return i;abort();}
bool writes_bit(const KOp&o){return o.base==OP_HMR||o.base==OP_BS0||o.base==OP_BS1||o.base==OP_BINV;}
bool sameGuard(const KOp&a,const KOp&b){return a.hascond==b.hascond&&(!a.hascond||a.cond==b.cond);}
int relation(const KOp&a,const KOp&b){
 if(!b.hascond||sameGuard(a,b))return 1;
 if(a.hascond&&(a.cond^b.cond)==0x80000000u)return -1;
 return 0;
}
// If an exact affine covector can be transported through a gate, update it by
// the inverse gate. For a deferred data update, transport its difference vector
// forward. Unknown classical branches and unsafe nonlinear interactions are barriers.
bool transport(Debt&s,const KOp&o){
 if(writes_bit(o)&&s.op.hascond&&o.bit==(s.op.cond&0x7fffffff))return false;
 int rel=relation(s.op,o);if(rel<0)return true;
 u32 a=o.q[0],b=o.q[1],t=o.q[2];
 auto reads=[&](u32 j){for(int k=0;k<s.n;k++)if(s.f[k].v[j])return true;return false;};
 auto differs=[&](u32 i,u32 j){for(int k=0;k<s.n;k++)if(s.f[k].v[i]!=s.f[k].v[j])return true;return false;};
 switch(o.base){
 case OP_NEG:case OP_BS0:case OP_BS1:case OP_BINV:return true;
 case OP_Z:return !s.d[a];
 case OP_CZ:return !s.d[a]&&!s.d[b];
 case OP_CCZ:return !s.d[a]&&!s.d[b]&&!s.d[t];
 case OP_X:
  if(!reads(a))return true;if(!rel)return false;
  for(int k=0;k<s.n;k++)if(s.f[k].v[a])s.f[k].c=!s.f[k].c;
  return true;
 case OP_CX:
  if(!reads(b)&&!s.d[a])return true;if(!rel)return false;
  for(int k=0;k<s.n;k++)if(s.f[k].v[b])s.f[k].v.flip(a);
  if(s.d[a])s.d.flip(b);return true;
 case OP_SWAP:
  if(!differs(a,b)&&s.d[a]==s.d[b])return true;if(!rel)return false;
  for(int k=0;k<s.n;k++)if(s.f[k].v[a]!=s.f[k].v[b]){s.f[k].v.flip(a);s.f[k].v.flip(b);}
  if(s.d[a]!=s.d[b]){s.d.flip(a);s.d.flip(b);}return true;
 case OP_CCX:
  return !s.d[a]&&!s.d[b]&&!reads(t);
 case OP_CSWAP:
  return !s.d[a]&&s.d[b]==s.d[t]&&!differs(b,t);
 case OP_HMR:case OP_R:
  return !reads(a)&&!s.d[a];
 default:abort();
 }
}
Debt makeDebt(u64 i,KOp o){
 Debt s{};s.i=i;s.op=o;s.n=o.base==OP_CCX?2:3;
 for(int j=0;j<s.n;j++)s.f[j].v=unit(o.q[j]);
 if(s.n==2)s.d=unit(o.q[2]);return s;
}
bool orthogonal(const Debt&s){for(int i=0;i<s.n;i++)if((s.f[i].v&s.d).count()%2)return false;return true;}
B mask(const vector<u32>&w){B r;for(u32 j:w)r.set(j);return r;}
// For n independent coordinates, calculate the exact ANF of
// product of transported affine covectors XOR the product of those coordinates.
int quotient(const Debt&s,const vector<u32>&w){
 int n=w.size();assert(s.n==n);B m=mask(w);
 int aff[3]={0,0,0};
 for(int j=0;j<n;j++){
  if((s.f[j].v&~m).any())return -1;
  for(int k=0;k<n;k++)if(s.f[j].v[w[k]])aff[j]|=1<<k;
 }
 int p[8]={0};
 for(int x=0;x<(1<<n);x++){
  bool v=true;for(int j=0;j<n;j++)v&=(bool(__builtin_parity((unsigned)(x&aff[j])))^s.f[j].c);
  p[x]=v^(x==(1<<n)-1);
 }
 for(int j=0;j<n;j++)for(int x=0;x<(1<<n);x++)if(x>>j&1)p[x]^=p[x^(1<<j)];
 if(p[(1<<n)-1])return -1;
 int r=0;for(int x=0;x<(1<<n);x++)if(p[x])r|=1<<x;return r;
}
void emitPhase(vector<KOp>&r,KOp o,int p,const vector<u32>&w){
 for(int x=0;x<(1<<(int)w.size());x++)if(p>>x&1){
  vector<u32> v;for(int j=0;j<(int)w.size();j++)if(x>>j&1)v.push_back(w[j]);
  if(v.empty())r.push_back(gate(o,OP_NEG));
  else if(v.size()==1)r.push_back(gate(o,OP_Z,v[0]));
  else if(v.size()==2)r.push_back(gate(o,OP_CZ,v[0],v[1]));
  else abort();
 }
}
void emitAffine(vector<KOp>&r,KOp o,const B&d,const B&v,bool c){
 assert((d&v).none());
 for(u32 t=0;t<900;t++)if(d[t]){
  if(c)r.push_back(gate(o,OP_X,t));
  for(u32 j=0;j<900;j++)if(v[j])r.push_back(gate(o,OP_CX,j,t));
 }
}
void emitLowerData(vector<KOp>&r,KOp o,const B&d,int p,u32 a,u32 b){
 assert(p>=0&&p<8);B v;if(p&2)v.set(a);if(p&4)v.set(b);
 emitAffine(r,o,d,v,p&1);
}
// A rank-one update x -> x + D*ab, on any number of target coordinates,
// implemented using exactly one CCX, including when target coordinates are dirty.
// Optionally return the matching cubic phase abc with two CZ gates.
void emitRankOne(vector<KOp>&r,KOp o,const B&d,u32 a,u32 b,int third=-1){
 if(d.none()){assert(third<0);return;}
 assert(!d[a]&&!d[b]);u32 t=pivot(d);
 if(third>=0)assert(!d[third]&&u32(third)!=a&&u32(third)!=b);
 vector<KOp> fan;
 for(u32 j=0;j<900;j++)if(d[j]&&j!=t)fan.push_back(gate(o,OP_CX,t,j));
 r.insert(r.end(),fan.begin(),fan.end());
 if(third>=0)r.push_back(gate(o,OP_CZ,t,third));
 r.push_back(gate(o,OP_CCX,a,b,t));
 if(third>=0)r.push_back(gate(o,OP_CZ,t,third));
 r.insert(r.end(),fan.rbegin(),fan.rend());
}
// Given a common line A in the span of homogeneous u,v, factor uv=A*B+linear.
// This also handles affine translations of u and v.
struct Split{B b,l;bool c;};
Split split(const Aff&u,const Aff&v,const B&a){
 assert(a==u.v||a==v.v||a==(u.v^v.v));assert(u.v.any()&&v.v.any()&&u.v!=v.v);
 B b=u.v==a?v.v:u.v;B l;
 if(u.v!=a&&v.v!=a)l=b;
 // If one input equals a and b is chosen as the other, no lower term.
 if(u.c)l^=v.v;if(v.c)l^=u.v;
 return {b,l,u.c&&v.c};
}
void emitProduct(vector<KOp>&r,KOp o,B a,B b,u32 t){
 assert(!a[t]&&!b[t]);
 if(a.none()||b.none())return;
 if(a==b){emitAffine(r,o,unit(t),a,false);return;}
 if((a&~b).none())swap(a,b);
 u32 i=pivot(a&~b),j=pivot(b);assert(i!=j&&i!=t&&j!=t);
 vector<KOp> v;
 // Compute a into i first: b may contain j but never i.
 for(u32 k=0;k<900;k++)if(a[k]&&k!=i)v.push_back(gate(o,OP_CX,k,i));
 for(u32 k=0;k<900;k++)if(b[k]&&k!=j)v.push_back(gate(o,OP_CX,k,j));
 r.insert(r.end(),v.begin(),v.end());r.push_back(gate(o,OP_CCX,i,j,t));r.insert(r.end(),v.rbegin(),v.rend());
}
optional<vector<KOp>> merge(const Debt&s,KOp o,int&kind){
 if(!sameGuard(s.op,o)||!orthogonal(s))return {};
 int op=o.base;u32 a=o.q[0],b=o.q[1],t=o.q[2];
 vector<KOp> r;
 if(s.n==2&&op==OP_CCX){
  if(s.d[a]||s.d[b])return {};
  int p=quotient(s,{a,b});
  if(p>=0){
   emitRankOne(r,o,s.d^unit(t),a,b);
   emitLowerData(r,o,s.d,p,a,b);kind=0;return r;
  }
  if(s.d!=unit(t))return {};
  B u=unit(a),v=unit(b);
  if(s.f[0].v[t]||s.f[1].v[t]||s.f[0].v.none()||s.f[1].v.none()||s.f[0].v==s.f[1].v)return {};
  array<B,3> old{s.f[0].v,s.f[1].v,s.f[0].v^s.f[1].v};
  for(const B&x:old)if(x==u||x==v||x==(u^v)){
   auto f=split(s.f[0],s.f[1],x),g=split(Aff{u,false},Aff{v,false},x);
   emitProduct(r,o,x,f.b^g.b,t);emitAffine(r,o,unit(t),f.l^g.l,f.c^g.c);kind=1;return r;
  }
  return {};
 }
 if(s.n==2&&op==OP_CCZ){
  if(s.d[a]||s.d[b]||s.d[t]||s.d.none())return {};
  u32 w[3]={a,b,t};for(int j=0;j<3;j++){
   u32 x=w[(j+1)%3],y=w[(j+2)%3],z=w[j];int p=quotient(s,{x,y});if(p<0)continue;
   emitRankOne(r,o,s.d,x,y,z);emitLowerData(r,o,s.d,p,x,y);kind=2;return r;
  }return {};
 }
 if(s.n==3&&op==OP_CCZ){
  int p=quotient(s,{a,b,t});if(p<0)return {};
  emitPhase(r,o,p,{a,b,t});kind=3;return r;
 }
 if(s.n==3&&op==OP_CCX){
  B u=s.f[0].v|s.f[1].v|s.f[2].v;
  u.reset(a);u.reset(b);if(u.count()!=1||u[t])return {};
  u32 z=pivot(u);int p=quotient(s,{a,b,z});if(p<0)return {};
  r.push_back(gate(o,OP_CZ,t,z));r.push_back(o);r.push_back(gate(o,OP_CZ,t,z));emitPhase(r,o,p,{a,b,z});kind=4;return r;
 }
 return {};
}
struct Search{
 Kmb&k;Opt writer;vector<Debt> debts;vector<u32> scopes;u64 window;size_t cap;
 u64 hits[5]={0,0,0,0,0},saved=0,probes=0,ccx=0,ccz=0,hmr=0,guardless=0;
 Search(Kmb&kk,u64 w,size_t c):k(kk),writer(kk,false,32),window(w),cap(c){debts.reserve(c);}
 void scan(){
  KDec d(k);KOp o;while(d.next(o)){
   u64 i=d.i-1;int op=o.base;
   if(op==OP_POP){debts.clear();if(o.hascond)scopes.push_back(o.cond&0x7fffffff);else{assert(!scopes.empty());scopes.pop_back();}continue;}
   if(writes_bit(o)&&find(scopes.begin(),scopes.end(),o.bit)!=scopes.end())debts.clear();
   if(op==OP_HMR)hmr++;if(op==OP_CCX)ccx++;if(op==OP_CCZ)ccz++;
   bool nonlinear=op==OP_CCX||op==OP_CCZ,found=false;
   if(nonlinear){
    for(auto it=debts.rbegin();it!=debts.rend();++it){
     if(i-it->i>window)continue;probes++;int kind=-1;auto r=merge(*it,o,kind);if(!r)continue;
     u64 newpaid=0;for(auto g:*r)if(g.base==OP_CCX||g.base==OP_CCZ||g.base==OP_CSWAP)newpaid++;
     assert(kind>=0&&kind<5&&newpaid<2);
     // Prevent overlapping intervals; all interior gates remain exactly original.
     if(r->size()>10000)continue;
     writer.patches[it->i]={};writer.patches[i]=move(*r);hits[kind]++;saved+=2-newpaid;
     if(scopes.empty()&&!o.hascond)guardless+=2-newpaid;
     cout<<"TRANSPORT "<<it->i<<" "<<i<<" kind "<<kind<<" old "<<int(it->op.base)<<" "<<op<<" new_paid "<<newpaid<<" guarded "<<(!scopes.empty()||o.hascond)<<"\n";
     found=true;break;
    }
   }
   if(found){debts.clear();continue;}
   size_t keep=0;for(size_t j=0;j<debts.size();j++)if(i-debts[j].i<=window&&transport(debts[j],o)){
    if(keep!=j)debts[keep]=move(debts[j]);keep++;
   }debts.resize(keep);
   if(nonlinear){assert(o.q[0]!=o.q[1]&&o.q[0]!=o.q[2]&&o.q[1]!=o.q[2]);
    if(debts.size()==cap)debts.erase(debts.begin());debts.push_back(makeDebt(i,o));}
  }
  assert(scopes.empty());
  cout<<"TRANSPORT_SCAN ops "<<k.nops<<" CCX "<<ccx<<" CCZ "<<ccz<<" HMR "<<hmr<<" probes "<<probes<<" data_plane "<<hits[0]<<" data_common_line "<<hits[1]<<" data_phase "<<hits[2]<<" phase_phase "<<hits[3]<<" phase_data "<<hits[4]<<" static_saved "<<saved<<" unconditional_saved "<<guardless<<"\n"<<flush;
 }
};
int main(int ac,char**av){
 assert(ac==5);Kmb k;k.load(av[1]);assert(k.nq==900);u64 w=stoull(av[3]);size_t cap=stoul(av[4]);assert(cap>0);
 Search s(k,w,cap);s.scan();s.writer.write(av[2]);
}
