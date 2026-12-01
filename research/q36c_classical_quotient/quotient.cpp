// SPDX-License-Identifier: Apache-2.0
// Quantum/classical quotient with backward-sliced classical shadow register.
// Exact 900Q q36c donor, original authors and NOTICE retained.
#define main previous_rank_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <bitset>
struct Rev{
 const Kmb&k;u64 i;size_t c[10];
 Rev(const Kmb&x):k(x),i(x.nops){for(int j=1;j<10;j++)c[j]=k.off[j]+k.len[j];}
 u32 get(int s){u32 x;c[s]-=4;memcpy(&x,&k.d[c[s]],4);return x;}
 bool next(KOp&o){
  if(!i)return false;--i;o={};o.op=k.d[--c[1]];o.base=o.op&127;o.nq=(o.op>>4)&3;
  if(o.nq==3){o.q[0]=get(2);o.q[1]=get(3);o.q[2]=get(4);}
  else if(o.nq==2){o.q[0]=get(5);o.q[1]=get(6);}
  else if(o.nq==1)o.q[0]=get(7);
  o.hasbit=o.op&64;if(o.hasbit)o.bit=get(8);
  o.hascond=o.op&128;if(o.hascond)o.cond=get(9);return true;
 }
};
struct Replace{vector<KOp> ops;vector<u32> deps;int kind;};
struct QC{
 Kmb&k;Algebra A;Opt writer;
 vector<F>Q,C,b,scope{one};vector<u8> meta,mirror;
 map<u64,Replace> patches;
 u64 hits[5]={},mirrors=0,extra=0,uncond=0;u32 scratch;
 QC(Kmb&kk,size_t cap):k(kk),A(cap),writer(kk,false,cap),
 Q(k.nq),C(k.nq),b(k.nb),meta(k.nops),mirror(k.nops),scratch(k.nb+k.nq){
  assert(k.nq==900);
  for(auto &[n,ids]:k.regs)for(u32 id:ids){u32 j=id&0x7fffffff;
   if(!n.empty()&&n[0]=='S'){assert(j<Q.size());Q[j]=A.fresh();}
   else if(!n.empty()&&n[0]=='E'){assert(j<b.size());b[j]=A.fresh();}
  }
 }
 u32 sh(u32 q){return k.nb+q;}
 F guard(u32 id){assert((id&0x7fffffff)<b.size());return id>>31?A.add(b[id&0x7fffffff],one):b[id&0x7fffffff];}
 int status(const F&f){return f.empty()?0:f==one?1:2;}
 void guarded(vector<KOp>&v,KOp op,const vector<u32>&c){
  for(u32 b:c)v.push_back(withcond(plain(OP_POP),b));
  v.push_back(op);
  for(size_t j=0;j<c.size();j++)v.push_back(plain(OP_POP));
 }
 KOp bit(KOp o,int op,u32 b){return bitgate(o,op,b);}
 // Add a guard for the actual value of a purely classical quantum wire.
 // Q may be a formal constant one; the stored C shadow is not changed.
 bool control(u32 q,vector<u32>&conds,vector<u32>&deps){
  assert(Q[q]==zero||Q[q]==one);bool flip=Q[q]==one;int s=status(C[q]);
  if(s<2)return bool(s)^flip;
  conds.push_back(sh(q)^(flip?0x80000000u:0));deps.push_back(q);return true;
 }
 // d = c0 XOR sum(C_i); generate a private classical parity guard only
 // when d is not a symbolically known constant.
 bool parityGuard(const vector<u32>&qs,bool c0,bool want,Replace&r,vector<u32>&conds){
  F d=c0?one:zero;for(u32 q:qs)d=xo(d,C[q]);
  if(d.empty()||d==one)return (d==one)==want;
  bool c=c0;
  for(u32 q:qs)if(C[q]==one)c=!c;
  r.ops.push_back(bit(plain(OP_BS0),c?OP_BS1:OP_BS0,scratch));
  for(u32 q:qs)if(status(C[q])==2){
   r.ops.push_back(withcond(bit(plain(OP_BINV),OP_BINV,scratch),sh(q)));r.deps.push_back(q);
  }
  conds.push_back(scratch^(want?0:0x80000000u));return true;
 }
 bool replacement(u64 i,KOp o){
  int op=o.base;u32 a=o.q[0],b0=o.q[1],t=o.q[2];
  Replace r{};vector<u32> conds,quant;
  if(op==OP_CSWAP){
   if(status(Q[a])==2)return false;r.kind=4;
   if(control(a,conds,r.deps))guarded(r.ops,gate(o,OP_SWAP,b0,t),conds);
  }else{
   int n=op==OP_CCX?2:3;u32 w[3]={a,b0,t};
   bool active=true;
   for(int j=0;j<n;j++)if(status(Q[w[j]])<2){if(!control(w[j],conds,r.deps))active=false;}else quant.push_back(w[j]);
   if((int)quant.size()<n){
    r.kind=0;
    if(active){
     if(op==OP_CCX){if(quant.empty())guarded(r.ops,gate(o,OP_X,t),conds);else guarded(r.ops,gate(o,OP_CX,quant[0],t),conds);}
     else {if(quant.empty())guarded(r.ops,gate(o,OP_NEG),conds);else if(quant.size()==1)guarded(r.ops,gate(o,OP_Z,quant[0]),conds);else guarded(r.ops,gate(o,OP_CZ,quant[0],quant[1]),conds);}
    }else r.deps.clear();
   }else{
    bool found=false;
    for(int j=0;j<n&&!found;j++)for(int l=j+1;l<n&&!found;l++){
     F d=xo(Q[w[j]],Q[w[l]]);if(d!=zero&&d!=one)continue;
     r.kind=op==OP_CCX?1:2;
     if(parityGuard({w[j],w[l]},d==one,false,r,conds)){
      if(op==OP_CCX)guarded(r.ops,gate(o,OP_CX,w[j],t),conds);
      else guarded(r.ops,gate(o,OP_CZ,w[j],w[3-j-l]),conds);
     }
     found=true;
    }
    if(!found&&op==OP_CCZ){
     F d=xo(xo(Q[a],Q[b0]),Q[t]);
     if(d==zero||d==one){
      r.kind=3;if(parityGuard({a,b0,t},d==one,true,r,conds))guarded(r.ops,gate(o,OP_CZ,a,b0),conds);found=true;
     }
    }
    if(!found)return false;
   }
  }
  hits[r.kind]++;if(scope.size()==1&&!o.hascond)uncond++;
  cout<<"QUOTIENT "<<i<<" old "<<op<<" kind "<<r.kind<<" shadow_deps "<<r.deps.size()<<" new_ops "<<r.ops.size()<<"\n";
  patches.emplace(i,move(r));return true;
 }
 void scan(){
  KDec d(k);KOp o;
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;u32 a=o.q[0],z=o.q[1],t=o.q[2];
   if(op==OP_POP){if(o.hascond)scope.push_back(A.prod(scope.back(),guard(o.cond)));else{assert(scope.size()>1);scope.pop_back();}continue;}
   F g=scope.back();if(o.hascond)g=A.prod(g,guard(o.cond));
   u8 m=0;for(int j=0;j<o.nq;j++)m|=status(C[o.q[j]])<<(2*j);
   if((op==OP_SWAP&&C[a]==C[z])||(op==OP_CSWAP&&C[z]==C[t]))m|=64;
   if(g.empty())m|=128;meta[i]=m;
   if(g.empty())continue;
   if(op==OP_CCX||op==OP_CCZ||op==OP_CSWAP)replacement(i,o);
   auto add=[&](F&x,const F&v){x=A.add(x,A.prod(g,v));};
   auto product=[&](const F&qa,const F&ca,const F&qb,const F&cb){
    F q=A.add(A.prod(qa,qb),A.add(A.prod(qa,cb),A.prod(qb,ca)));
    F c=A.prod(ca,cb);return make_pair(move(q),move(c));
   };
   switch(op){
    case OP_X:C[a]=A.add(C[a],g);break;
    case OP_CX:add(Q[z],Q[a]);add(C[z],C[a]);break;
    case OP_CCX:{auto p=product(Q[a],C[a],Q[z],C[z]);add(Q[t],p.first);add(C[t],p.second);break;}
    case OP_SWAP:{
     F q=A.prod(g,A.add(Q[a],Q[z])),c=A.prod(g,A.add(C[a],C[z]));
     Q[a]=A.add(Q[a],q);Q[z]=A.add(Q[z],q);C[a]=A.add(C[a],c);C[z]=A.add(C[z],c);break;
    }
    case OP_CSWAP:{
     auto p=product(Q[a],C[a],A.add(Q[z],Q[t]),A.add(C[z],C[t]));
     F q=A.prod(g,p.first),c=A.prod(g,p.second);
     Q[z]=A.add(Q[z],q);Q[t]=A.add(Q[t],q);C[z]=A.add(C[z],c);C[t]=A.add(C[t],c);break;
    }
    case OP_R:case OP_HMR:
     Q[a]=A.sel(g,Q[a],zero);C[a]=A.sel(g,C[a],zero);
     if(op==OP_HMR)b[o.bit]=A.sel(g,b[o.bit],A.fresh());break;
    case OP_BS0:b[o.bit]=A.sel(g,b[o.bit],zero);break;
    case OP_BS1:b[o.bit]=A.sel(g,b[o.bit],one);break;
    case OP_BINV:b[o.bit]=A.add(b[o.bit],g);break;
    case OP_NEG:case OP_Z:case OP_CZ:case OP_CCZ:break;
    default:abort();
   }
  }
  assert(scope.size()==1);
  cout<<"QUOTIENT_SCAN ops "<<k.nops<<" classical "<<hits[0]<<" equal_pair_data "<<hits[1]<<" equal_pair_phase "<<hits[2]<<" triple_relation "<<hits[3]<<" classical_swap "<<hits[4]<<" static_saved "<<patches.size()<<" unconditional_saved "<<uncond<<" overflow "<<A.overflow<<"\n"<<flush;
 }
 void slice(){
  if(patches.empty())return;
  bitset<900> live;Rev d(k);KOp o;int depth=0;
  while(d.next(o)){
   u64 i=d.i;int op=o.base;u32 a=o.q[0],z=o.q[1],t=o.q[2];u8 m=meta[i];
   if(op==OP_POP){if(!o.hascond)depth++;else{assert(depth);depth--;}continue;}
   int s=m&3,v=(m>>2)&3;bool need=false;
   if(!(m&128))switch(op){
    case OP_X:need=live[a];break;
    case OP_CX:need=live[z]&&s!=0;if(need&&s==2)live.set(a);break;
    case OP_CCX:need=live[t]&&s!=0&&v!=0;if(need){if(s==2)live.set(a);if(v==2)live.set(z);}break;
    case OP_SWAP:need=(live[a]||live[z])&&!(m&64);if(need){live.set(a);live.set(z);}break;
    case OP_CSWAP:need=(live[z]||live[t])&&s!=0&&!(m&64);if(need){live.set(z);live.set(t);if(s==2)live.set(a);}break;
    case OP_HMR:case OP_R:need=live[a];if(!depth&&!o.hascond)live.reset(a);break;
    default:break;
   }
   if(need){mirror[i]=1;mirrors++;}
   auto it=patches.find(i);if(it!=patches.end())for(u32 w:it->second.deps)live.set(w);
  }
  assert(depth==0);
  bool dynamic=mirrors!=0;
  for(auto &[i,r]:patches)if(!r.deps.empty()){dynamic=true;break;}
  if(dynamic){
   writer.scratch=901;assert(k.nb+writer.scratch<((1U<<30)/1536));
   for(u32 j=0;j<901;j++)writer.init.push_back(bit(plain(OP_BS0),OP_BS0,k.nb+j));
  }
  cout<<"SHADOW_SLICE mirrored_original_ops "<<mirrors<<" live_at_entry "<<live.count()<<" added_classical_bits "<<writer.scratch<<"\n"<<flush;
 }
 vector<KOp> shadow(KOp o,u8 m){
  vector<KOp>r;u32 a=o.q[0],z=o.q[1],t=o.q[2];int s=m&3,v=(m>>2)&3;
  auto toggle=[&](u32 target,vector<u32> conds){guarded(r,bit(o,OP_BINV,sh(target)),conds);};
  switch(o.base){
   case OP_X:toggle(a,{});break;
   case OP_CX:{vector<u32>g;if(s==2)g.push_back(sh(a));toggle(z,g);break;}
   case OP_CCX:{vector<u32>g;if(s==2)g.push_back(sh(a));if(v==2)g.push_back(sh(z));toggle(t,g);break;}
   case OP_SWAP:toggle(a,{sh(z)});toggle(z,{sh(a)});toggle(a,{sh(z)});break;
   case OP_CSWAP:{
    vector<u32>g;if(s==2)g.push_back(sh(a));
    auto u=g;u.push_back(sh(t));toggle(z,u);u=g;u.push_back(sh(z));toggle(t,u);u=g;u.push_back(sh(t));toggle(z,u);break;
   }
   case OP_R:case OP_HMR:r.push_back(bit(o,OP_BS0,sh(a)));break;
   default:abort();
  }return r;
 }
 void save(const char*path){
  slice();
  KDec d(k);KOp o;
  while(d.next(o)){
   u64 i=d.i-1;auto it=patches.find(i);if(it==patches.end()&&!mirror[i])continue;
   vector<KOp>r;
   if(mirror[i]&&o.base==OP_HMR){auto v=shadow(o,meta[i]);r.insert(r.end(),v.begin(),v.end());}
   if(it==patches.end())r.push_back(o);else r.insert(r.end(),it->second.ops.begin(),it->second.ops.end());
   if(mirror[i]&&o.base!=OP_HMR){auto v=shadow(o,meta[i]);r.insert(r.end(),v.begin(),v.end());}
   extra+=r.size();assert(extra<200000000);writer.patches.emplace(i,move(r));
  }
  cout<<"SHADOW_EMIT patches "<<writer.patches.size()<<" emitted_ops "<<extra<<"\n"<<flush;
  writer.write(path);
 }
};
int main(int ac,char**av){assert(ac==4);Kmb k;k.load(av[1]);QC p(k,stoul(av[3]));p.scan();p.save(av[2]);}
