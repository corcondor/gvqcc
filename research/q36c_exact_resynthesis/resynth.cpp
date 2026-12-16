// SPDX-License-Identifier: Apache-2.0
// Exact symbolic transport: independent Boolean atoms, no sampled equality.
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
struct Target{u64 at;F third;};
struct Echo{u64 ccx;u32 t,c;};
using Patches=map<u64,vector<KOp>>;
static bool paid(int op){return op==OP_CCX||op==OP_CCZ||op==OP_CSWAP;}
KOp gate(KOp g,int op,u32 a=0,u32 b=0,u32 c=0){g.base=op;g.op=op|(g.op&128);g.nq=(op>>4)&3;g.q[0]=a;g.q[1]=b;g.q[2]=c;g.hasbit=false;g.bit=0;return g;}
// Test linear dependencies on a finite set of affine expressions without creating atoms.
F xor_exact(F a,const F&b){F r;set_symmetric_difference(a.begin(),a.end(),b.begin(),b.end(),back_inserter(r));return r;}
bool reachable(const vector<F>&forms,int assignment){for(int s=1;s<(1<<(int)forms.size());s++){F x;for(int j=0;j<(int)forms.size();j++)if(s>>j&1)x=xor_exact(move(x),forms[j]);if((x==zero||x==one)&&(__builtin_parity((unsigned)(s&assignment))!=(x==one)))return false;}return true;}
// Synthesize a degree <=2 Boolean phase in the actual three wires on the whole affine support.
// Include effective classical predicate as fourth affine form; restrict it to 1.
// Search all 128 Clifford polynomials (constant, Z, CZ), choose shortest.
bool cubic_rewrite(const F&k,const F&a,const F&b,const F&c,KOp g,vector<KOp>&out){
 if(k.empty())return false;
 vector<F> fs{a,b,c,k};int domain=0;for(int s=0;s<8;s++)if(reachable(fs,s|8))domain|=1<<s;
 if(domain==0)return false;
 int best=-1,n=8;for(int mask=0;mask<128;mask++){int nn=__builtin_popcount((unsigned)mask);if(nn>=n)continue;bool ok=true;for(int s=0;s<8;s++)if(domain>>s&1){int A=s&1,B=s>>1&1,C=s>>2&1;int mon=1|(A<<1)|(B<<2)|(C<<3)|((A&B)<<4)|((A&C)<<5)|((B&C)<<6);if(__builtin_parity((unsigned)(mask&mon))!=(A&B&C)){ok=false;break;}}if(ok){best=mask;n=nn;}}
 if(best<0)return false;
 if(best&1)out.push_back(gate(g,OP_NEG));
 for(int j=0;j<3;j++)if(best>>(j+1)&1)out.push_back(gate(g,OP_Z,g.q[j]));
 if(best&16)out.push_back(gate(g,OP_CZ,g.q[0],g.q[1]));
 if(best&32)out.push_back(gate(g,OP_CZ,g.q[0],g.q[2]));
 if(best&64)out.push_back(gate(g,OP_CZ,g.q[1],g.q[2]));
 return true;
}
bool product_rewrite(const F&k,const F&a,const F&b,KOp g,vector<KOp>&out){
 if(k.empty())return false;
 vector<F> fs{a,b,k};int domain=0;for(int s=0;s<4;s++)if(reachable(fs,s|4))domain|=1<<s;
 if(!domain)return false;
 for(int mask:{0,1,2,4,3,5,6,7}){bool ok=true;for(int s=0;s<4;s++)if(domain>>s&1){int A=s&1,B=s>>1&1;int mon=1|(A<<1)|(B<<2);if(__builtin_parity((unsigned)(mask&mon))!=(A&B)){ok=false;break;}}if(ok){if(mask&1)out.push_back(gate(g,OP_X,g.q[2]));if(mask&2)out.push_back(gate(g,OP_CX,g.q[0],g.q[2]));if(mask&4)out.push_back(gate(g,OP_CX,g.q[1],g.q[2]));return true;}}
 return false;
}
struct Survey{
 Kmb& K;size_t cap;map<Pair,vector<Target>> targets;map<u64,Echo> echoes;Patches local;u64 probes=0,dead=0;map<u64,vector<KOp>> before,after;
 Survey(Kmb&k,size_t c):K(k),cap(c){}
 void scan(bool first){
 Algebra A(cap);vector<F> q(K.nq),b(K.nb),scope{one};KDec d(K);KOp o;
 for(auto &[name,ids]:K.regs)for(u32 id:ids){u32 i=id&0x7fffffffu;if(name.size()&&name[0]=='S'){assert(i<q.size());q[i]=A.fresh();}else if(name.size()&&name[0]=='E'){assert(i<b.size());b[i]=A.fresh();}}
 auto guard=[&](u32 c){assert((c&0x7fffffff)<b.size());return c>>31?A.add(b[c&0x7fffffff],one):b[c];};
 u64 count=0,ccz=0,ccx=0,localcount=0;
 while(d.next(o)){
 u64 i=d.i-1;u32 a=o.q[0],c=o.q[1],t=o.q[2];int op=o.base;
 if(op==OP_POP){if(o.hascond)scope.push_back(A.prod(scope.back(),guard(o.cond)));else{assert(scope.size()>1);scope.pop_back();}continue;}
 F k=scope.back();if(o.hascond)k=A.prod(k,guard(o.cond));if(k.empty()){if(first&&paid(op))dead++;continue;}
 if(paid(op))count++;
 if(op==OP_CCZ){
 ccz++;
 if(first){vector<KOp> r;if(cubic_rewrite(k,q[a],q[c],q[t],o,r)){local.emplace(i,move(r));localcount++;}
 else {u32 v[3]={a,c,t};for(int j=0;j<3;j++){F p=A.prod(q[v[(j+1)%3]],q[v[(j+2)%3]]);targets[{p,k}].push_back({i,q[v[j]]});}}}
 else if(!local.count(i)){u32 v[3]={a,c,t};for(int j=0;j<3;j++)(void)A.prod(q[v[(j+1)%3]],q[v[(j+2)%3]]);}
 }
 F p;
 if(op==OP_CCX){ccx++;p=A.prod(q[a],q[c]);
 if(first){vector<KOp> r;if(product_rewrite(k,q[a],q[c],o,r)){local.emplace(i,move(r));localcount++;}}
 else if(!local.count(i)){auto it=targets.find({p,k});if(it!=targets.end()&&p!=zero&&p!=one){
 for(auto &z:it->second){if(echoes.count(z.at)||z.at==i)continue;for(u32 w=0;w<K.nq;w++)if(w!=t){probes++;if(q[w]==z.third){echoes[z.at]={i,t,w};before[i].push_back(gate(o,OP_CZ,t,w));after[i].push_back(gate(o,OP_CZ,t,w));break;}}}}}}
 // All gates still interpreted as original; proposed edits preserve each bit path.
 switch(op){
 case OP_CCX:q[t]=A.add(q[t],A.prod(k,p));break;
 case OP_CSWAP:{F z=A.prod(A.prod(k,q[a]),A.add(q[c],q[t]));q[c]=A.add(q[c],z);q[t]=A.add(q[t],z);break;}
 case OP_CX:q[c]=A.add(q[c],A.prod(k,q[a]));break;
 case OP_SWAP:{F z=q[a];q[a]=A.sel(k,q[a],q[c]);q[c]=A.sel(k,q[c],z);break;}
 case OP_X:q[a]=A.add(q[a],k);break;
 case OP_R:q[a]=A.sel(k,q[a],zero);break;
 case OP_BS0:b[o.bit]=A.sel(k,b[o.bit],zero);break;
 case OP_BS1:b[o.bit]=A.sel(k,b[o.bit],one);break;
 case OP_BINV:b[o.bit]=A.add(b[o.bit],k);break;
 case OP_HMR:q[a]=A.sel(k,q[a],zero);b[o.bit]=A.sel(k,b[o.bit],A.fresh());break;
 case OP_CCZ:case OP_CZ:case OP_Z:case OP_NEG:break;
 default:fprintf(stderr,"unknown opcode %d\n",op);abort();
 }
 }
 assert(scope.size()==1);cout<<"PASS "<<first<<" paid_live "<<count<<" CCX "<<ccx<<" CCZ "<<ccz<<" atoms "<<A.next<<" overflow "<<A.overflow<<" local "<<localcount<<" echo "<<echoes.size()<<" probes "<<probes<<"\n"<<flush;
 // Atom IDs must reproduce exactly between passes. All extra queries use no fresh atoms.
 static u32 check=0;static u64 over=0;if(first){check=A.next;over=A.overflow;}else assert(check==A.next&&over==A.overflow);
 }
 void write(const char*path,const char*mapfile){
 vector<u8> s1;array<vector<u32>,10>s;s1.reserve(K.nops);for(int j=2;j<=9;j++)s[j].reserve(K.len[j]/4);
 auto emit=[&](const KOp&g){s1.push_back(g.op);if(g.nq==3){s[2].push_back(g.q[0]);s[3].push_back(g.q[1]);s[4].push_back(g.q[2]);}else if(g.nq==2){s[5].push_back(g.q[0]);s[6].push_back(g.q[1]);}else if(g.nq==1)s[7].push_back(g.q[0]);if(g.hasbit)s[8].push_back(g.bit);if(g.hascond)s[9].push_back(g.cond);};
 KDec d(K);KOp o;ofstream hm(mapfile,ios::binary);assert(hm);u64 npaid=0;
 while(d.next(o)){u64 i=d.i-1;auto x=before.find(i);if(x!=before.end())for(auto g:x->second)emit(g);
 if(o.base==OP_HMR)hm.write((char*)&i,8);
 auto it=local.find(i);if(it!=local.end()){for(auto g:it->second)emit(g);npaid++;cout<<"LOCAL "<<i<<" "<<(int)o.base<<" "<<it->second.size()<<"\n";}
 else if(echoes.count(i)){npaid++;auto e=echoes[i];cout<<"ECHO "<<i<<" "<<e.ccx<<" "<<e.t<<" "<<e.c<<"\n";}
 else emit(o);
 auto y=after.find(i);if(y!=after.end())for(auto g:y->second)emit(g);}
 assert(hm.good());ofstream f(path,ios::binary);assert(f);u8 h[104];memcpy(h,K.d.data(),104);u64 h9[9];memcpy(h9,h+32,72);h9[0]=s1.size();h9[1]=s[2].size();h9[2]=s[5].size();h9[3]=s[7].size();h9[4]=s[8].size();h9[5]=s[9].size();memcpy(h+32,h9,72);f.write((char*)h,104);
 auto sec=[&](u64 t,const char*p,u64 n){f.write((char*)&t,8);f.write((char*)&n,8);if(n)f.write(p,n);};size_t pos=104;vector<pair<size_t,size_t>>tail;
 while(pos+16<=K.d.size()){u64 a[2];memcpy(a,&K.d[pos],16);if(a[0]==0)f.write((char*)&K.d[pos],16+a[1]);else if(a[0]>=10)tail.push_back({pos,16+a[1]});pos+=16+a[1];}
 sec(1,(char*)s1.data(),s1.size());for(int j=2;j<=9;j++)sec(j,(char*)s[j].data(),s[j].size()*4);for(auto [p,n]:tail)f.write((char*)&K.d[p],n);assert(f.good());
 cout<<"EXACT_RESYNTHESIS static_removed "<<npaid<<" new_ops "<<s1.size()<<" dead_not_counted "<<dead<<"\n"<<flush;
 }
};
int main(int ac,char**av){assert(ac==5);Kmb k;k.load(av[1]);assert(k.nq==900);Survey s(k,stoul(av[4]));s.scan(true);s.scan(false);s.write(av[2],av[3]);}
