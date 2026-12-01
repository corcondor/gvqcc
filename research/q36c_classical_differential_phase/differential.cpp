// SPDX-License-Identifier: Apache-2.0
// Exact classical-controlled differential phase extraction. Original donor credits retained.
#define main prior_rank_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
struct DAction{u64 i;KOp o;};
struct DDebt{u64 i;KOp start;map<u32,F> d;vector<DAction> log;bool dynamic=false;};
struct Differential{
 Kmb&k;Opt writer;Algebra A;vector<F>b,scope{one};
 vector<DDebt> active;size_t limit;u64 horizon,accepted=0,staticOnly=0,dynamicCount=0,probes=0,phaseCorrections=0;
 Differential(Kmb&kk,size_t cap,u64 w):k(kk),writer(kk,false,32),A(32),b(k.nb),limit(cap),horizon(w){
  for(auto &[name,ids]:k.regs)if(!name.empty()&&name[0]=='E')for(u32 id:ids)b[id&0x7fffffff]=A.fresh();
 }
 F guard(u32 c){assert((c&0x7fffffff)<b.size());return c>>31?A.add(b[c&0x7fffffff],one):b[c&0x7fffffff];}
 F get(const DDebt&d,u32 q){auto it=d.d.find(q);return it==d.d.end()?zero:it->second;}
 bool has(const DDebt&d,u32 q){return d.d.count(q);}
 void set(DDebt&d,u32 q,F f){if(f.empty())d.d.erase(q);else{if(f!=one)d.dynamic=true;d.d[q]=move(f);}}
 bool source(const DDebt&d,u32 q){return q==d.start.q[0]||q==d.start.q[1];}
 bool step(DDebt&d,KOp o,u64 i,const F&g){
  int op=o.base;u32 a=o.q[0],z=o.q[1],t=o.q[2];
  if(g.empty())return true;
  switch(op){
   case OP_X:if(source(d,a))return false;break;
   case OP_CX:
    if(source(d,z))return false;
    if(has(d,a)){d.log.push_back({i,o});set(d,z,A.add(get(d,z),A.prod(g,get(d,a))));}
    break;
   case OP_CCX:if(source(d,t)||has(d,a)||has(d,z))return false;break;
   case OP_SWAP:{
    if(source(d,a)||source(d,z))return false;
    F v=A.prod(g,A.add(get(d,a),get(d,z)));
    if(!v.empty()){d.log.push_back({i,o});set(d,a,A.add(get(d,a),v));set(d,z,A.add(get(d,z),v));}
    break;
   }
   case OP_CSWAP:if(source(d,z)||source(d,t)||has(d,a)||get(d,z)!=get(d,t))return false;break;
   case OP_Z:if(has(d,a))d.log.push_back({i,o});break;
   case OP_CZ:
    if(has(d,a)||has(d,z)){
     if((has(d,a)&&source(d,z))||(has(d,z)&&source(d,a)))d.log.push_back({i,o});
     else return false;
    }break;
   case OP_CCZ:if(has(d,a)||has(d,z)||has(d,t))return false;break;
   case OP_HMR:
    if(source(d,a))return false;
    if(has(d,a)){d.log.push_back({i,o});set(d,a,A.sel(g,get(d,a),zero));}
    break;
   case OP_R:if(source(d,a)||has(d,a))return false;break;
   case OP_NEG:case OP_BS0:case OP_BS1:case OP_BINV:break;
   default:abort();
  }
  return d.d.size()<=32&&d.log.size()<=4096;
 }
 u32 sh(u32 q){return k.nb+q;}
 KOp bit(int op,u32 j){return bitgate(plain(OP_BS0),op,j);}
 void inside(vector<KOp>&r,KOp op,const vector<u32>&guards){
  for(u32 c:guards)r.push_back(withcond(plain(OP_POP),c));
  r.push_back(op);for(size_t j=0;j<guards.size();j++)r.push_back(plain(OP_POP));
 }
 void underOriginal(vector<KOp>&r,KOp original,const vector<KOp>&body){
  if(original.hascond)r.push_back(withcond(plain(OP_POP),original.cond));
  r.insert(r.end(),body.begin(),body.end());
  if(original.hascond)r.push_back(plain(OP_POP));
 }
 KOp strip(KOp o){o.hascond=false;o.op=o.base;o.cond=0;return o;}
 void accept(const DDebt&d){
  assert(d.d.empty());
  bool dyn=d.dynamic;
  if(dyn&&writer.scratch==0){
   writer.scratch=900;assert(k.nb+900<((1U<<30)/1536));
   for(u32 j=0;j<900;j++)writer.init.push_back(bit(OP_BS0,sh(j)));
  }
  vector<KOp> init;
  if(dyn)underOriginal(init,d.start,{bit(OP_BS1,sh(d.start.q[2]))});
  assert(writer.patches.emplace(d.i,move(init)).second);
  // For the constant-coefficient case, replay the exact direction with no
  // shadow bits. Every nonconstant intermediate direction selects the
  // dynamic implementation instead.
  std::set<u32> D;D.insert(d.start.q[2]);
  u32 a=d.start.q[0],b0=d.start.q[1];
  for(auto &s:d.log){
   KOp o=s.o;int op=o.base;u32 x=o.q[0],y=o.q[1];vector<KOp> body{strip(o)},r;
   auto correction=[&](u32 q,vector<u32> g){
    if(dyn)g.push_back(sh(q));
    inside(body,plain(OP_CZ,a,b0),g);phaseCorrections++;
   };
   if(op==OP_CX){
    if(dyn)inside(body,bit(OP_BINV,sh(y)),{sh(x)});
    else{assert(D.count(x));if(D.count(y))D.erase(y);else D.insert(y);}
   }else if(op==OP_SWAP){
    if(dyn){inside(body,bit(OP_BINV,sh(x)),{sh(y)});inside(body,bit(OP_BINV,sh(y)),{sh(x)});inside(body,bit(OP_BINV,sh(x)),{sh(y)});}
    else{bool p=D.count(x),q=D.count(y);if(p!=q){D.erase(x);D.erase(y);D.insert(p?y:x);}}
   }else if(op==OP_Z){if(!dyn)assert(D.count(x));correction(x,{});}
   else if(op==OP_CZ){u32 q=source(d,x)?y:x;if(!dyn)assert(D.count(q));correction(q,{});}
   else if(op==OP_HMR){
    if(!dyn)assert(D.count(x));correction(x,{o.bit});
    if(dyn)body.push_back(bit(OP_BS0,sh(x)));else D.erase(x);
   }else abort();
   underOriginal(r,o,body);
   assert(writer.patches.emplace(s.i,move(r)).second);
  }
  if(!dyn)assert(D.empty());
  accepted++;if(dyn)dynamicCount++;else staticOnly++;
  cout<<"DIFF_ACCEPT "<<d.i<<" "<<d.log.back().i<<" dynamic "<<dyn<<" actions "<<d.log.size()<<"\n";
 }
 void scan(){
  KDec d(k);KOp o;
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;
   if(op==OP_POP){if(o.hascond)scope.push_back(A.prod(scope.back(),guard(o.cond)));else{assert(scope.size()>1);scope.pop_back();}continue;}
   F g=scope.back();if(o.hascond)g=A.prod(g,guard(o.cond));
   bool found=false;size_t w=0;
   for(size_t j=0;j<active.size();j++){
    auto &x=active[j];if(i-x.i>horizon)continue;probes++;
    if(!step(x,o,i,g))continue;
    if(x.d.empty()){assert(!x.log.empty());accept(x);found=true;break;}
    if(w!=j)active[w]=move(x);w++;
   }
   if(found)active.clear();else active.resize(w);
   if(!found&&op==OP_CCX&&!g.empty()){
    assert(o.q[0]!=o.q[1]&&o.q[0]!=o.q[2]&&o.q[1]!=o.q[2]);
    DDebt x{};x.i=i;x.start=o;set(x,o.q[2],g);
    if(active.size()==limit)active.erase(active.begin());
    active.push_back(move(x));
   }
   if(g.empty())continue;
   switch(op){
    case OP_HMR:b[o.bit]=A.sel(g,b[o.bit],A.fresh());break;
    case OP_BS0:b[o.bit]=A.sel(g,b[o.bit],zero);break;
    case OP_BS1:b[o.bit]=A.sel(g,b[o.bit],one);break;
    case OP_BINV:b[o.bit]=A.add(b[o.bit],g);break;
    default:break;
   }
  }
  assert(scope.size()==1);
  cout<<"DIFF_SCAN ops "<<k.nops<<" probes "<<probes<<" static "<<staticOnly<<" dynamic "<<dynamicCount<<" phase_corrections "<<phaseCorrections<<" static_saved "<<accepted<<" extra_bits "<<writer.scratch<<"\n"<<flush;
 }
};
int main(int ac,char**av){assert(ac==5);Kmb k;k.load(av[1]);assert(k.nq==900);Differential d(k,stoul(av[3]),stoull(av[4]));d.scan();d.writer.write(av[2]);}
