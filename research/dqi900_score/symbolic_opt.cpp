#include "vendor/native.hpp"
// Exact Boolean-expression identities on the prepared input registers.
// Opaque product atoms are interned by their FULL factors; no hash-only proof.
using Form=vector<U>;using Factors=vector<Form>;
Form xo(const Form&a,const Form&b){Form c;set_symmetric_difference(a.begin(),a.end(),b.begin(),b.end(),back_inserter(c));return c;}
bool zero(const Form&a){return a.empty();}bool one(const Form&a){return a==Form{0};}
struct Lit{U bit;L version;bool negative;bool operator<(const Lit&o)const{return tie(bit,version,negative)<tie(o.bit,o.version,o.negative);}bool operator==(const Lit&o)const{return bit==o.bit&&version==o.version&&negative==o.negative;}};
struct Guard{bool dead=false;vector<Lit>lits;};
struct Patch{L index;Gate old;vector<Gate>nw;string reason;};
struct Pending{L index;Gate gate;Form guard;vector<Form>forms;bool live=true;};
struct Engine{
 Reader&r;vector<Form>q;vector<int8_t>known;vector<L>version;vector<Guard>stack;
 map<Factors,Form>products;map<vector<Lit>,Form>guards;U next=1,nextvar=1;
 vector<Form>monovars{Form{}};map<Form,U>monoids{{Form{},0}};
 map<pair<U,L>,U>literal_atoms;vector<pair<U,bool>>assumptions;
 map<Form,size_t>phase;map<Factors,vector<size_t>>pairs;vector<Pending>pending;
 map<L,Patch>patches;map<string,L>reasons;L epochs=0,maxform=0,quantum=0,span_tests=0,span_hits=0,cache_hits=0;bool resync=false;
 Engine(Reader&rr):r(rr),q(r.Q),known(r.B,0),version(r.B,0),stack(1){
  for(auto reg:r.regs){U nl,n;memcpy(&nl,reg.ptr,4);memcpy(&n,reg.ptr+4,4);
   for(U j=0;j<n;j++){U id;memcpy(&id,reg.ptr+8+nl+4*j,4);if(id>>31)q[id&0x7fffffff]={atom()};else known[id]=-1;}
  }
 }
 U intern(Form vars){auto it=monoids.find(vars);if(it!=monoids.end())return it->second;U id=next++;monoids.emplace(vars,id);monovars.push_back(move(vars));assert(monovars.size()==next);return id;}
 U atom(){return intern({nextvar++});}
 void epoch(){map<Form,Form>same;products.clear();guards.clear();phase.clear();pairs.clear();pending.clear();literal_atoms.clear();assumptions.clear();next=nextvar=1;monovars={Form{}};monoids={{Form{},0}};
  for(auto&f:q)if(!zero(f)&&!one(f)){auto it=same.find(f);if(it==same.end())it=same.emplace(f,Form{atom()}).first;f=it->second;}epochs++;
 }
 Guard condition(Guard g,U b){if(g.dead)return g;bool neg=b>>31;b&=0x7fffffff;assert(b<r.B);
  if(known[b]>=0){if(bool(known[b])==neg)g.dead=true;return g;}
  g.lits.push_back({b,version[b],neg});sort(g.lits.begin(),g.lits.end());g.lits.erase(unique(g.lits.begin(),g.lits.end()),g.lits.end());
  for(size_t i=1;i<g.lits.size();i++)if(g.lits[i].bit==g.lits[i-1].bit&&g.lits[i].version==g.lits[i-1].version&&g.lits[i].negative!=g.lits[i-1].negative)g.dead=true;
  return g;
 }
 Form guard(const Guard&g){assumptions.clear();if(g.dead)return {};if(g.lits.empty())return {0};Factors factors;
  for(auto l:g.lits){auto key=make_pair(l.bit,l.version);auto it=literal_atoms.find(key);if(it==literal_atoms.end())it=literal_atoms.emplace(key,atom()).first;
   U id=it->second;assert(monovars[id].size()==1);assumptions.push_back({monovars[id][0],!l.negative});factors.push_back(l.negative?xo({0},{id}):Form{id});}
  auto it=guards.find(g.lits);if(it!=guards.end())return it->second;Form result=prod(factors);guards.emplace(g.lits,result);return result;
 }
 Form prod(Factors f){Factors a;for(auto x:f){if(zero(x))return {};if(!one(x))a.push_back(move(x));}
  sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());
  for(size_t i=0;i<a.size();i++)for(size_t j=i+1;j<a.size();j++)if(xo(a[i],a[j])==Form{0})return {};
  if(a.empty())return {0};if(a.size()==1)return a[0];
  if(a.size()==2){Form c=xo(xo(a[0],a[1]),{0});Factors p{a[0],c},q{a[1],c};sort(p.begin(),p.end());sort(q.begin(),q.end());a=min(a,min(p,q));}
  auto cached=products.find(a);if(cached!=products.end())return cached->second;
  Form result{0};bool fallback=false;
  for(auto&factor:a){
   if(result.size()*factor.size()>64){fallback=true;break;}
   set<U>parity;
   for(U x:result)for(U y:factor){Form vars;set_union(monovars[x].begin(),monovars[x].end(),monovars[y].begin(),monovars[y].end(),back_inserter(vars));
    if(vars.size()>6){fallback=true;break;}U id=intern(move(vars));auto it=parity.find(id);if(it==parity.end())parity.insert(id);else parity.erase(it);
   }
   if(fallback)break;result.assign(parity.begin(),parity.end());if(result.empty())break;
  }
  if(fallback)result={atom()};products.emplace(a,result);return result;
 }
 Form effective(const Form&f,const Form&g){if(f==g)return {0};if(xo(f,g)==Form{0})return {};if(assumptions.empty())return f;
  set<U>parity;for(U term:f){Form vars;bool vanish=false;for(U v:monovars[term]){bool fixed=false;for(auto [a,b]:assumptions)if(a==v){fixed=true;if(!b)vanish=true;break;}if(!fixed)vars.push_back(v);}
   if(vanish)continue;U id=intern(move(vars));auto it=parity.find(id);if(it==parity.end())parity.insert(id);else parity.erase(it);
  }return Form(parity.begin(),parity.end());
 }
 void change(L i,Gate old,vector<Gate>nw,string why){patches[i]={i,old,move(nw),why};reasons[why]++;}
 Gate reduced(Gate g,int ar,U a=0,U b=0,U t=0){g.op=(g.op&128)|(ar==0?0:ar==1?16:ar==2?32:48);g.a=a;g.b=b;g.t=t;return g;}
 vector<U> reuse(const Form&delta,U target,const Form&G){
  cache_hits++;
  vector<Form>specialized;const vector<Form>*live=&q;
  if(!one(G)){specialized.reserve(r.Q);for(auto&f:q)specialized.push_back(effective(f,G));live=&specialized;}
  const auto&v=*live;
  for(U w=0;w<r.Q;w++)if(w!=target&&v[w]==delta){span_hits++;return {w};}
  // Exact single-wire reuse is always attempted above. Bound only the
  // optional Gaussian search; missed witnesses cannot authorize a rewrite.
  if(span_tests>=2048||delta.size()>64)return {};
  bool present=false;for(U atom:delta){bool found=atom==0;for(U w=0;w<r.Q&&!found;w++)if(w!=target&&binary_search(v[w].begin(),v[w].end(),atom))found=true;if(!found)return {};present=true;}
  if(!present)return {};span_tests++;
  struct Row{Form f;array<L,15>w{};};map<U,Row>basis;
  // One constant is available as an X gate; all other witnesses are live wires.
  Row constant;constant.f={0};constant.w[14]|=1ull<<4;basis.emplace(0,move(constant));
  for(U w=0;w<r.Q;w++)if(w!=target&&!v[w].empty()){
   Row row;row.f=v[w];row.w[w/64]|=1ull<<(w%64);
   while(!row.f.empty()){
    U pivot=row.f.back();auto it=basis.find(pivot);if(it==basis.end()){basis.emplace(pivot,move(row));break;}
    row.f=xo(row.f,it->second.f);for(int j=0;j<15;j++)row.w[j]^=it->second.w[j];
   }
  }
  Row answer;answer.f=delta;
  while(!answer.f.empty()){
   auto it=basis.find(answer.f.back());if(it==basis.end())return {};
   answer.f=xo(answer.f,it->second.f);for(int j=0;j<15;j++)answer.w[j]^=it->second.w[j];
  }
  vector<U>result;for(U w=0;w<=r.Q;w++)if(answer.w[w/64]>>(w%64)&1)result.push_back(w);
  if(result.size()>64)return {};span_hits++;return result;
 }
 void phase_gate(L i,Gate g,Form G){
  int ar=(g.op>>4)&3;vector<U>wires;if(ar>=1)wires.push_back(g.a);if(ar>=2)wires.push_back(g.b);if(ar==3)wires.push_back(g.t);
  map<Form,U>representatives;bool dead=zero(G);
  for(U w:wires){Form f=effective(q[w],G);if(zero(f))dead=true;else if(!one(f))representatives.emplace(f,w);}
  vector<Form>fs;vector<U>ws;for(auto&[f,w]:representatives){fs.push_back(f);ws.push_back(w);}
  for(size_t a=0;a<fs.size();a++)for(size_t b=a+1;b<fs.size();b++)if(xo(fs[a],fs[b])==Form{0})dead=true;
  if(dead){change(i,g,{},"zero_phase");return;}
  Gate ng=reduced(g,fs.size(),ws.size()>0?ws[0]:0,ws.size()>1?ws[1]:0,ws.size()>2?ws[2]:0);
  if(fs.size()!=wires.size())change(i,g,{ng},"phase_degree_reduction");
  Factors key=fs;key.push_back(G);Form expression=prod(key);
  if(expression.empty()){change(i,g,{},"boolean_ring_zero_phase");return;}
  if(ar==3&&!patches.count(i)){
   Form under_guard=prod(fs);
   {auto witnesses=reuse(under_guard,r.Q,G);if(!witnesses.empty()){vector<Gate>replacement;
     for(U w:witnesses){Gate h=g;if(w==r.Q){h.op=(g.op&128);h.a=h.b=h.t=0;}else{h.op=16|(g.op&128);h.a=w;h.b=h.t=0;}replacement.push_back(h);}
     change(i,g,replacement,"boolean_ring_clifford_phase");return;
   }}
  }
  auto old=phase.find(expression);
  if(old!=phase.end()&&pending[old->second].live){auto&p=pending[old->second];change(p.index,p.gate,{},"phase_pair_cancel");change(i,g,{},"phase_pair_cancel");p.live=false;phase.erase(old);return;}
  if(fs.size()==3){
   for(int omit=0;omit<3;omit++){
    Factors keypair{G};for(int j=0;j<3;j++)if(j!=omit)keypair.push_back(fs[j]);
    auto it=pairs.find(keypair);if(it==pairs.end())continue;
    for(auto pidx:it->second){auto&p=pending[pidx];if(!p.live)continue;Form other;
     for(auto&f:p.forms)if(f!=keypair[1]&&f!=keypair[2])other=f;
     if(other.empty())continue;int found=-1;
     for(U w=0;w<r.Q;w++)if(w!=ws[omit]&&effective(q[w],G)==other){found=w;break;}
     if(found<0||U(found)==ws[(omit+1)%3]||U(found)==ws[(omit+2)%3])continue;
     Gate cx;cx.op=33|(g.op&128);cx.a=found;cx.b=ws[omit];cx.cond=g.cond;
     change(p.index,p.gate,{},"shared_pair_fusion");change(i,g,{cx,ng,cx},"shared_pair_fusion");p.live=false;return;
    }
   }
  }
  size_t id=pending.size();pending.push_back({i,g,G,fs,true});phase[expression]=id;
  if(fs.size()==3)for(int omit=0;omit<3;omit++){Factors keypair{G};for(int j=0;j<3;j++)if(j!=omit)keypair.push_back(fs[j]);pairs[keypair].push_back(id);}
 }
 void step(L i,Gate g){
  if((i&&i%100000==0)||next>10000||resync){epoch();resync=false;}int op=g.op&127;
  if(g.op==129){stack.push_back(condition(stack.back(),g.cond));return;}
  if(op==1){assert(stack.size()>1);stack.pop_back();return;}
  Guard scope=stack.back();if(g.op&128)scope=condition(move(scope),g.cond);
  if(op==64||op==65||op==66){assert(g.bit<r.B);if(!scope.dead){version[g.bit]++;
   if(op==64){if(scope.lits.empty()||known[g.bit]==0)known[g.bit]=0;else known[g.bit]=-1;}
   if(op==65){if(scope.lits.empty()||known[g.bit]==1)known[g.bit]=1;else known[g.bit]=-1;}
   if(op==66){if(scope.lits.empty()&&known[g.bit]>=0)known[g.bit]^=1;else known[g.bit]=-1;}
  }return;}
  if(op==80){if(!scope.dead){version[g.bit]++;known[g.bit]=-1;}}
  if(op==6||op==7){throw runtime_error("unsupported dynamic opcode");}
  if(op==0||op==16||op==32||op==48){Form G=guard(scope);phase_gate(i,g,G);return;}
  if(op==17||op==18||op==33||op==34||op==49||op==50||op==80){
   quantum++;Form G=guard(scope);
   if(op==17)q[g.a]=xo(q[g.a],G);
   if(op==18||op==80)q[g.a]=xo(q[g.a],prod({q[g.a],G}));
   if(op==33)q[g.b]=xo(q[g.b],prod({q[g.a],G}));
   if(op==34){Form d=prod({xo(q[g.a],q[g.b]),G});q[g.a]=xo(q[g.a],d);q[g.b]=xo(q[g.b],d);}
   if(op==49){Form a=effective(q[g.a],G),b=effective(q[g.b],G);
    U previous_next=next;Form delta=prod({q[g.a],q[g.b],G});
    if(zero(G)||zero(a)||zero(b)||xo(a,b)==Form{0})change(i,g,{},"zero_ccx");
    else if(one(a)&&one(b)){Gate h=g;h.op=17|(g.op&128);h.a=g.t;change(i,g,{h},"constant_ccx");}
    else if(one(a)||one(b)||a==b){Gate h=g;h.op=33|(g.op&128);h.a=one(a)?g.b:g.a;h.b=g.t;change(i,g,{h},"linear_ccx");}
    Form under_guard=prod({a,b});
    bool seen=all_of(under_guard.begin(),under_guard.end(),[&](U id){return id<previous_next;});
    if(!patches.count(i)&&!zero(delta)&&seen){
     auto witnesses=reuse(under_guard,g.t,G);
     if(!witnesses.empty()){
      vector<Gate>replacement;
      for(U w:witnesses){Gate h=g;if(w==r.Q){h.op=17|(g.op&128);h.a=g.t;h.b=h.t=0;}else{h.op=33|(g.op&128);h.a=w;h.b=g.t;h.t=0;}replacement.push_back(h);}
      change(i,g,replacement,"live_nonlinear_span");
     }
    }
    // Existing UPA35 V11 method ported to this 316k lineage. The target
    // holds exactly ab under the original guard. Measure it and repay the
    // X-basis measurement phase using the unchanged controls.
    if(!patches.count(i)&&effective(q[g.t],G)==prod({a,b})&&!zero(G)){
     Gate hm;hm.op=80|(g.op&128);hm.a=g.t;hm.bit=r.B;hm.cond=g.cond;
     Gate cz;cz.op=160;cz.a=g.a;cz.b=g.b;cz.cond=r.B;
     Gate clear;clear.op=64;clear.bit=r.B;
     change(i,g,{hm,cz,clear},"hmr_product_erasure");
    }
    q[g.t]=xo(q[g.t],delta);
   }
   if(op==50){Form a=effective(q[g.a],G);
    if(zero(G)||zero(a)||q[g.b]==q[g.t])change(i,g,{},"zero_cswap");
    else if(one(a)){Gate h=g;h.op=34|(g.op&128);h.a=g.b;h.b=g.t;change(i,g,{h},"constant_cswap");}
    Form d=prod({q[g.a],xo(q[g.b],q[g.t]),G});q[g.b]=xo(q[g.b],d);q[g.t]=xo(q[g.t],d);
   }
   for(U w:{g.a,g.b,g.t})if(w<r.Q){maxform=max<L>(maxform,q[w].size());if(q[w].size()>512)resync=true;}return;
  }
  throw runtime_error("unknown op "+to_string(g.op));
 }
};
void putgate(ostream&f,Gate g){f.put(char(g.op));for(U v:{g.a,g.b,g.t,g.bit,g.cond})f.write((char*)&v,4);}
int main(int argc,char**argv){assert(argc==3||argc==4);Reader r(argv[1]);assert(r.Q==900);if(argc==3)assert(r.counts[0]==495745960);else assert(string(argv[3])=="--fixture");Engine e(r);
 for(L i=0;i<r.counts[0];i++){e.step(i,r.read(i));if(i%10000000==0)cerr<<"scan "<<i<<" patches "<<e.patches.size()<<"\n";}
 assert(e.stack.size()==1);ofstream f(string(argv[2])+".bin",ios::binary);f.write("QPT90001",8);L n=e.patches.size();f.write((char*)&n,8);
 L paid_before=0,paid_after=0,ops_delta=0;for(auto&[i,p]:e.patches){f.write((char*)&i,8);U n=p.nw.size();f.write((char*)&n,4);putgate(f,p.old);paid_before+=((p.old.op&48)==48);ops_delta+=int(n)-1;
  for(auto g:p.nw){putgate(f,g);paid_after+=((g.op&48)==48);}}
 ofstream j(string(argv[2])+".json");j<<"{\"source_operations\":"<<r.counts[0]<<",\"patches\":"<<e.patches.size()<<",\"static_paid_delta\":"<<int64_t(paid_after)-int64_t(paid_before)<<",\"operations_delta\":"<<int64_t(ops_delta)<<",\"quantum_width\":900,\"max_symbolic_form\":"<<e.maxform<<",\"epochs\":"<<e.epochs<<",\"span_tests\":"<<e.span_tests<<",\"span_hits\":"<<e.span_hits<<",\"product_cache_hits\":"<<e.cache_hits<<",\"rules\":{";bool first=true;
 for(auto&[k,v]:e.reasons){if(!first)j<<",";first=false;j<<"\""<<k<<"\":"<<v;}j<<"}}\n";assert(f&&j);
}
