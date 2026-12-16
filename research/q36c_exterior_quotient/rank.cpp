// SPDX-License-Identifier: Apache-2.0
// Exterior-degree quotient synthesis over exact symbolic Boolean atoms, no sampled predicates.
// Original circuit: Syed Asad Ali et al., Konrad / Tony Li / Atakan Aldemir / Team ThemBones.
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <unordered_map>
#include <fstream>
#include <iostream>
#include <set>
#include <tuple>
#include <limits>
#include <deque>
using namespace std;
using F=vector<u32>;
const F zero{},one{0};
struct Pair {F a,b;bool operator==(const Pair&o)const{return a==o.a&&b==o.b;} bool operator<(const Pair&o)const{return tie(a,b)<tie(o.a,o.b);}};
struct Hash {size_t operator()(const Pair&x)const{size_t h=17;for(u32 a:x.a)h=(h^a)*1099511628211ULL;h=(h^0xffffffff)*1099511628211ULL;for(u32 a:x.b)h=(h^a)*1099511628211ULL;return h;}};
struct Algebra{
 u32 next=1;u64 overflow=0;size_t cap;unordered_map<Pair,u32,Hash> memo;
 Algebra(size_t n):cap(n){}
 F fresh(){assert(next!=0xffffffff);return {next++};}
 F add(const F&a,const F&b){F x;set_symmetric_difference(a.begin(),a.end(),b.begin(),b.end(),back_inserter(x));if(x.size()>cap){overflow++;return fresh();}return x;}
 F prod(const F&a,const F&b){if(a.empty()||b.empty())return zero;if(a==one)return b;if(b==one||a==b)return a;bool ca=a[0]==0,cb=b[0]==0;F x(a.begin()+ca,a.end()),y(b.begin()+cb,b.end());if(x==y)return ca==cb?a:zero;if(y<x)swap(x,y);Pair k{x,y};auto it=memo.find(k);u32 n;if(it==memo.end()){n=fresh()[0];if(memo.size()>200000)memo.clear();memo.emplace(move(k),n);}else n=it->second;F z{n};if(ca)z=add(z,F(b.begin()+cb,b.end()));if(cb)z=add(z,F(a.begin()+ca,a.end()));if(ca&&cb)z=add(z,one);return z;}
 F sel(const F&k,const F&a,const F&b){if(k.empty()||a==b)return a;if(k==one)return b;return add(a,prod(k,add(a,b)));}
};

using Patch=map<u64,vector<KOp>>;
F xo(const F&a,const F&b){F r;set_symmetric_difference(a.begin(),a.end(),b.begin(),b.end(),back_inserter(r));return r;}
F lin(F a){if(!a.empty()&&a.front()==0)a.erase(a.begin());return a;}
// Canonical basis of the homogeneous span (constants removed).
vector<F> basis(vector<F> a){
 map<u32,F> B;
 for(F f:a){f=lin(f);while(!f.empty()){u32 p=f.back();auto it=B.find(p);if(it==B.end()){B[p]=f;break;}f=xo(f,it->second);}}
 for(auto i=B.begin();i!=B.end();++i)for(auto j=next(i);j!=B.end();++j)if(binary_search(j->second.begin(),j->second.end(),i->first))j->second=xo(j->second,i->second);
 vector<F> r;for(auto &z:B)r.push_back(z.second);return r;
}
// Represent an earlier affine value exactly in the current physical chart.
int chart(const F&f,const vector<F>&v){
 int n=v.size();for(int m=0;m<(1<<(n+1));m++){F r=(m>>n&1)?one:zero;for(int j=0;j<n;j++)if(m>>j&1)r=xo(r,v[j]);if(r==f)return m;}return -1;
}
bool ev(int a,int s,int n){return __builtin_parity((unsigned)(a&((1<<n)-1)&s))^(a>>n&1);}
int poly(vector<int> coeff,int n,int degree){
 for(int i=0;i<n;i++)for(int s=0;s<(1<<n);s++)if(s>>i&1)coeff[s]^=coeff[s^(1<<i)];
 int p=0;for(int s=0;s<(1<<n);s++)if(coeff[s]){if(__builtin_popcount((unsigned)s)>degree)return -1;p|=1<<s;}return p;
}
KOp gate(KOp o,int k,u32 a=0,u32 b=0,u32 c=0){
 o.base=k;o.op=k|(o.hascond?128:0);o.nq=(k>>4)&3;o.q[0]=a;o.q[1]=b;o.q[2]=c;o.bit=0;o.hasbit=false;return o;
}
KOp plain(int k,u32 a=0,u32 b=0,u32 c=0){KOp x{};return gate(x,k,a,b,c);}
KOp bitgate(KOp o,int k,u32 bit){o=gate(o,k);o.op=k|(o.hascond?128:0);o.hasbit=true;o.bit=bit;return o;}
KOp withcond(KOp o,u32 bit){o.hascond=true;o.cond=bit;o.op=o.base|128;return o;}

struct Rec{u64 i;KOp op;F guard;vector<F> a;size_t depth;};
struct Opt{
 Kmb&k;bool phase;size_t cap;Algebra A;vector<F> q,b,scope{one};vector<u64> read;vector<deque<Rec>> history;map<vector<F>,vector<Rec>> cubic;map<pair<vector<F>,F>,vector<pair<Rec,int>>> pairmap;
 Patch patches;u32 scratch=0;vector<KOp> init;u64 cancel=0,parity=0,factor=0,tests=0,lastCommit=0,rankgroups=0;
 Opt(Kmb&kk,bool p,size_t c):k(kk),phase(p),cap(c),A(c),q(k.nq),b(k.nb),read(k.nq),history(k.nq){
  for(auto &[name,ids]:k.regs)for(u32 id:ids){u32 j=id&0x7fffffff;if(name.size()&&name[0]=='S')q[j]=A.fresh();else if(name.size()&&name[0]=='E')b[j]=A.fresh();}
 }
 bool used(const Rec&a){return patches.count(a.i);}
 F guard(u32 i){u32 j=i&0x7fffffff;assert(j<b.size());return i>>31?A.add(b[j],one):b[j];}
 vector<KOp> lower(KOp at,int m,vector<u32> wires,bool isphase,u32 target=0){
  vector<KOp> r;int n=wires.size();for(int s=0;s<(1<<n);s++)if(m>>s&1){int d=__builtin_popcount((unsigned)s);vector<u32>w;for(int j=0;j<n;j++)if(s>>j&1)w.push_back(wires[j]);
   if(isphase){if(d==0)r.push_back(gate(at,OP_NEG));else if(d==1)r.push_back(gate(at,OP_Z,w[0]));else if(d==2)r.push_back(gate(at,OP_CZ,w[0],w[1]));else abort();}
   else {if(d==0)r.push_back(gate(at,OP_X,target));else if(d==1)r.push_back(gate(at,OP_CX,w[0],target));else abort();}
  }return r;
 }
 int diffpoly(const Rec&a,const Rec&z,int n){
  vector<int> m;for(auto f:a.a){int t=chart(f,z.a);if(t<0)return -1;m.push_back(t);}
  vector<int>d(1<<n);for(int s=0;s<(1<<n);s++){bool old=true;for(int t:m)old&=ev(t,s,n);d[s]=old^(s==((1<<n)-1));}
  return poly(d,n,n-1);
 }
 vector<u32> wires(const Rec&z){return phase?vector<u32>{z.op.q[0],z.op.q[1],z.op.q[2]}:vector<u32>{z.op.q[0],z.op.q[1]};}
 void sameSpan(const Rec&a,const Rec&z,int p){
  assert(!used(a)&&!used(z));auto w=wires(z);
  if(a.guard==z.guard){patches[a.i]={};patches[z.i]=lower(z.op,p,w,phase,z.op.q[2]);cancel++;cout<<"RANK_CANCEL "<<a.i<<" "<<z.i<<" lower "<<p<<"\n";}
  else {
   assert(z.depth==0);u32 c=k.nb+scratch++;assert(c<((1U<<30)/1536));init.push_back(bitgate(plain(OP_BS0),OP_BS0,c));patches[a.i]={bitgate(a.op,OP_BINV,c)};
   auto r=lower(withcond(plain(z.op.base,z.op.q[0],z.op.q[1],z.op.q[2]),c),p,w,phase,z.op.q[2]);
   r.push_back(bitgate(z.op,OP_BINV,c));r.push_back(withcond(plain(z.op.base,z.op.q[0],z.op.q[1],z.op.q[2]),c));r.push_back(bitgate(plain(OP_BS0),OP_BS0,c));patches[z.i]=r;parity++;cout<<"RANK_PARITY "<<a.i<<" "<<z.i<<" lower "<<p<<"\n";
  }
 }
 // Exact common-plane (phase) / common-line (data) factorization.
 // At the later site the old extra control must exist in another wire up to complement.
 bool factorPair(const Rec&a,const Rec&z,int ai,int zi){
  int n=phase?3:2;if(a.guard!=z.guard||used(a))return false;
  vector<F> common;vector<u32>w;for(int j=0;j<n;j++)if(j!=zi){common.push_back(z.a[j]);w.push_back(z.op.q[j]);}
  vector<int> m;for(int j=0;j<n;j++)if(j!=ai){int f=chart(a.a[j],common);if(f<0)return false;m.push_back(f);}
  // For phase common plane must be full rank; for data common line nonzero.
  if((int)basis(common).size()!=n-1)return false;
  for(u32 u=0;u<k.nq;u++){
   if(u==z.op.q[0]||u==z.op.q[1]||u==z.op.q[2])continue;
   if(lin(q[u])!=lin(a.a[ai]))continue;
   bool flip=(q[u]!=a.a[ai]);if(flip&&xo(q[u],one)!=a.a[ai])continue;
   // variables: common controls, current extra, old extra physical wire.
   vector<int>d(1<<(n+1));for(int s=0;s<(1<<(n+1));s++){bool old=true;for(int f:m)old&=ev(f,s,n-1);old&=bool((s>>n&1)^flip);bool cp=(s&((1<<(n-1))-1))==((1<<(n-1))-1);bool orig=cp&&bool(s>>(n-1)&1);bool merged=cp&&bool(((s>>(n-1))^(s>>n))&1);d[s]=old^orig^merged;}
   int p=poly(d,n+1,n-1);if(p<0)continue;
   auto ww=w;ww.push_back(z.op.q[zi]);ww.push_back(u);
   auto r=lower(z.op,p,ww,phase,z.op.q[2]);auto cx=gate(z.op,OP_CX,u,z.op.q[zi]);r.push_back(cx);r.push_back(z.op);r.push_back(cx);
   patches[a.i]={};patches[z.i]=r;factor++;cout<<"RANK_FACTOR "<<a.i<<" "<<z.i<<" extra "<<u<<" lower "<<p<<"\n";return true;
  }return false;
 }
 void phase_search(Rec z){
  auto span=basis(z.a);if(span.size()!=3)return;auto &old=cubic[span];if(!old.empty())rankgroups++;
  for(auto it=old.rbegin();it!=old.rend();++it){if(used(*it)|| (it->guard!=z.guard&&z.depth!=0))continue;tests++;int p=diffpoly(*it,z,3);if(p>=0){sameSpan(*it,z,p);return;}}
  for(int j=0;j<3;j++){vector<F> c;for(int l=0;l<3;l++)if(l!=j)c.push_back(z.a[l]);auto it=pairmap.find({basis(c),z.guard});if(it==pairmap.end())continue;for(auto x=it->second.rbegin();x!=it->second.rend();++x){if(used(x->first))continue;tests++;if(factorPair(x->first,z,x->second,j))return;}}
  old.push_back(z);for(int j=0;j<3;j++){vector<F> c;for(int l=0;l<3;l++)if(l!=j)c.push_back(z.a[l]);pairmap[{basis(c),z.guard}].push_back({z,j});}
 }
 void data_search(Rec z){
  u32 t=z.op.q[2];auto &old=history[t];while(!old.empty()&&(old.front().i+1<=read[t]||old.front().i<lastCommit))old.pop_front();
  auto span=basis(z.a);if(span.size()!=2)return;
  for(auto it=old.rbegin();it!=old.rend();++it){auto&a=*it;if(used(a)|| (a.guard!=z.guard&&z.depth!=0))continue;tests++;if(basis(a.a)==span){int p=diffpoly(a,z,2);if(p>=0){sameSpan(a,z,p);lastCommit=z.i+1;return;}}}
  for(auto it=old.rbegin();it!=old.rend();++it){auto&a=*it;if(used(a)||a.guard!=z.guard)continue;for(int ai=0;ai<2;ai++)for(int zi=0;zi<2;zi++)if(lin(a.a[1-ai])==lin(z.a[1-zi])){tests++;if(factorPair(a,z,ai,zi)){lastCommit=z.i+1;return;}}}
  old.push_back(z);if(old.size()>64)old.pop_front();
 }
 void scan(){
  KDec d(k);KOp o;auto rd=[&](u32 j,u64 i){read[j]=i+1;};
  u64 ccx=0,ccz=0,hmr=0,paid=0,dead=0;
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;u32 a=o.q[0],c=o.q[1],t=o.q[2];
   if(op==OP_POP){if(o.hascond)scope.push_back(A.prod(scope.back(),guard(o.cond)));else{assert(scope.size()>1);scope.pop_back();}continue;}
   F g=scope.back();if(o.hascond)g=A.prod(g,guard(o.cond));
   bool ispaid=op==OP_CCX||op==OP_CCZ||op==OP_CSWAP;if(ispaid)paid++;if(op==OP_CCX)ccx++;if(op==OP_CCZ)ccz++;if(op==OP_HMR)hmr++;
   if(g.empty()){if(ispaid)dead++;continue;}
   if((phase&&op==OP_CCZ)||(!phase&&op==OP_CCX)){Rec z{i,o,g,phase?vector<F>{q[a],q[c],q[t]}:vector<F>{q[a],q[c]},scope.size()-1};if(phase)phase_search(z);else data_search(z);}
   switch(op){
    case OP_NEG:break;
    case OP_Z:rd(a,i);break;
    case OP_CZ:rd(a,i);rd(c,i);break;
    case OP_CCZ:rd(a,i);rd(c,i);rd(t,i);break;
    case OP_X:q[a]=A.add(q[a],g);break;
    case OP_CX:rd(a,i);q[c]=A.add(q[c],A.prod(g,q[a]));break;
    case OP_CCX:rd(a,i);rd(c,i);q[t]=A.add(q[t],A.prod(g,A.prod(q[a],q[c])));break;
    case OP_R:rd(a,i);q[a]=A.sel(g,q[a],zero);break;
    case OP_SWAP:{rd(a,i);rd(c,i);F x=q[a];q[a]=A.sel(g,q[a],q[c]);q[c]=A.sel(g,q[c],x);break;}
    case OP_CSWAP:{rd(a,i);rd(c,i);rd(t,i);F x=A.prod(A.prod(g,q[a]),A.add(q[c],q[t]));q[c]=A.add(q[c],x);q[t]=A.add(q[t],x);break;}
    case OP_HMR:rd(a,i);q[a]=A.sel(g,q[a],zero);b[o.bit]=A.sel(g,b[o.bit],A.fresh());break;
    case OP_BS0:b[o.bit]=A.sel(g,b[o.bit],zero);break;
    case OP_BS1:b[o.bit]=A.sel(g,b[o.bit],one);break;
    case OP_BINV:b[o.bit]=A.add(b[o.bit],g);break;
    default:abort();
   }
  }
  assert(scope.size()==1);cout<<"RANK_SCAN "<<(phase?"phase":"data")<<" ops "<<k.nops<<" paid "<<paid<<" dead "<<dead<<" atoms "<<A.next<<" overflow "<<A.overflow<<" groups "<<rankgroups<<" tests "<<tests<<" cancel "<<cancel<<" parity "<<parity<<" factor "<<factor<<" static_saved "<<2*cancel+parity+factor<<"\n"<<flush;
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
int main(int n,char**v){assert(n==5);Kmb k;k.load(v[1]);assert(k.nq==900);string m=v[3];assert(m=="phase"||m=="data");Opt o(k,m=="phase",stoul(v[4]));o.scan();o.write(v[2]);}
