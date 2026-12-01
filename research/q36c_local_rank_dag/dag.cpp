// SPDX-License-Identifier: Apache-2.0
// Path-local product DAG and exact live affine-subspace reuse.
// Original q36c donor attribution and Apache-2.0 NOTICE retained.
#define main prior_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <bitset>
#include <optional>
#include <unordered_set>
struct FH{
 size_t operator()(const F&v)const{size_t h=0xcbf29ce484222325ULL;for(u32 x:v)h=(h^x)*1099511628211ULL;return h;}
};
struct DAG:Algebra{
 unordered_map<F,u32,FH> mono;
 unordered_map<u32,F> factors;
 size_t budget,qcap;
 DAG(size_t c,size_t p):Algebra(c),budget(p),qcap(c*4){}
 void renew(){next=1;memo.clear();mono.clear();factors.clear();}
 F addq(const F&a,const F&b){F r=xo(a,b);if(r.size()>qcap){overflow++;return fresh();}return r;}
 u32 product(u32 a,u32 b){
  if(!a||a==b)return b;if(!b)return a;
  auto ai=factors.find(a),bi=factors.find(b);
  F x=ai==factors.end()?F{a}:ai->second,y=bi==factors.end()?F{b}:bi->second,z;
  set_union(x.begin(),x.end(),y.begin(),y.end(),back_inserter(z));
  if(z==x)return a;if(z==y)return b;
  if(z.size()>8)return Algebra::prod(F{a},F{b})[0];
  auto it=mono.find(z);if(it!=mono.end())return it->second;
  if(mono.size()>=200000){mono.clear();factors.clear();}
  u32 id=fresh()[0];mono.emplace(z,id);factors.emplace(id,move(z));return id;
 }
 F prod(const F&a,const F&b){
  if(a.empty()||b.empty()||a==one||b==one||a==b)return Algebra::prod(a,b);
  if(xo(a,b)==one)return zero;
  if(a.size()*b.size()>budget)return Algebra::prod(a,b);
  F v;v.reserve(a.size()*b.size());
  for(u32 x:a)for(u32 y:b)v.push_back(product(x,y));
  sort(v.begin(),v.end());F r;
  for(size_t i=0,j;i<v.size();i=j){for(j=i+1;j<v.size()&&v[j]==v[i];j++);if((j-i)&1)r.push_back(v[i]);}
  return r.size()>qcap?Algebra::prod(a,b):r;
 }
 F choose(const F&g,const F&x,const F&y){
  if(g.empty()||x==y)return x;if(g==one)return y;
  return addq(x,prod(g,addq(x,y)));
 }
};
struct Frame{
 F g;bool dead=false;
 unordered_map<u32,F> q,b;
};
using Assignment=map<u32,bool>;
struct Row{F f,coef;};
struct Representation{bool ok=false;F coeff;vector<u32> classical;};
struct LiveDAG{
 Kmb&k;Opt writer;DAG A;
 vector<F> q,b;vector<u32> ver;
 vector<Frame> frames;u32 epoch=1;u64 lastCut=0,period;
 deque<u32> recent;
 u64 cuts=0,queries=0,filtered=0,solves=0,ccx=0,ccz=0,dead=0,classicalFactors=0,maxSupport=0,hmr=0;
 u64 maxBasis=0,opsAdded=0,phaseRank=0,spanRank=0;
 LiveDAG(Kmb&kk,size_t cap,size_t p,u64 w):k(kk),writer(kk,false,cap),A(cap,p),q(k.nq),b(k.nb),ver(k.nb,1),period(w){
  for(auto &[n,v]:k.regs)for(u32 j:v){j&=0x7fffffff;if(n[0]=='S')q[j]=A.fresh();else if(n[0]=='E')b[j]=A.fresh();}
 }
 bool inactive()const{return !frames.empty()&&frames.back().dead;}
 void remember(u32 j){recent.push_back(j);if(recent.size()>256)recent.pop_front();}
 F& getb(u32 j){
  assert(j<b.size());
  if(ver[j]!=epoch){if(b[j]!=zero&&b[j]!=one)b[j]=A.fresh();ver[j]=epoch;}return b[j];
 }
 F guard(u32 j){u32 z=j&0x7fffffff;remember(z);return j>>31?xo(getb(z),one):getb(z);}
 void setq(u32 j,F x){
  if(q[j]==x)return;
  if(!frames.empty())frames.back().q.try_emplace(j,q[j]);
  q[j]=move(x);
 }
 void setb(u32 j,F x){
  auto &old=getb(j);if(old==x)return;
  if(!frames.empty())frames.back().b.try_emplace(j,old);
  old=move(x);remember(j);
 }
 void push(u32 cond){
  if(inactive()){frames.push_back(Frame{zero,true,{},{}});return;}
  F g=guard(cond);frames.push_back(Frame{g,g.empty(),{},{}});
  if(!g.empty())setb(cond&0x7fffffff,(cond>>31)?zero:one);
 }
 void pop(){
  assert(!frames.empty());Frame f=move(frames.back());frames.pop_back();
  if(f.dead)return;
  for(auto &[j,old]:f.q){
   F now=A.choose(f.g,old,q[j]);
   if(!frames.empty()&&now!=old)frames.back().q.try_emplace(j,old);
   q[j]=move(now);
  }
  for(auto &[j,old]:f.b){
   F now=A.choose(f.g,old,getb(j));
   if(!frames.empty()&&now!=old)frames.back().b.try_emplace(j,old);
   getb(j)=move(now);
  }
 }
 void cut(u64 i){
  assert(frames.empty());
  // Preserve exactly established equalities and complements; all other
  // coordinates become independent atoms, never sampled values.
  auto old=move(q);q.resize(k.nq);A.renew();++epoch;assert(epoch);cuts++;lastCut=i;
  map<F,F> pairs;
  for(u32 j=0;j<q.size();j++){
   if(old[j]==zero||old[j]==one){q[j]=old[j];continue;}
   bool c=old[j].front()==0;F key=lin(old[j]);auto it=pairs.find(key);
   if(it==pairs.end())it=pairs.emplace(move(key),A.fresh()).first;
   q[j]=c?xo(it->second,one):it->second;
  }
 }
 bool known(const F&g,Assignment&as){
  if(g==one)return true;if(g.empty())return false;
  u32 x;bool v;
  if(g.size()==1){x=g[0];v=true;}
  else if(g.size()==2&&g[0]==0){x=g[1];v=false;}
  else return true;
  auto add=[&](u32 j,bool v0){auto [it,ok]=as.emplace(j,v0);return ok||it->second==v0;};
  if(!add(x,v))return false;
  if(v){auto it=A.factors.find(x);if(it!=A.factors.end())for(u32 a:it->second)if(!add(a,true))return false;}
  return true;
 }
 F specialize(const F&f,const Assignment&as){
  if(as.empty()||f.empty())return f;
  F out;out.reserve(f.size());
  for(u32 x:f){
   if(!x){out.push_back(0);continue;}
   auto it=as.find(x);
   if(it!=as.end()){if(it->second)out.push_back(0);continue;}
   auto a=A.factors.find(x);
   if(a==A.factors.end()){out.push_back(x);continue;}
   bool changed=false,kill=false;F left;
   for(u32 y:a->second){
    auto j=as.find(y);
    if(j==as.end())left.push_back(y);
    else {changed=true;if(!j->second){kill=true;break;}}
   }
   if(kill)continue;if(!changed){out.push_back(x);continue;}
   u32 v=0;for(u32 y:left)v=A.product(v,y);out.push_back(v);
  }
  sort(out.begin(),out.end());F r;
  for(size_t i=0,j;i<out.size();i=j){for(j=i+1;j<out.size()&&out[j]==out[i];j++);if((j-i)&1)r.push_back(out[i]);}
  return r;
 }
 Representation solve(F p,u32 forbidden,bool quantum,const F&g,const vector<F>& factors0){
  queries++;Assignment as;
  for(auto&f:frames)if(!known(f.g,as))return {true,{},{}};
  if(!known(g,as))return {true,{},{}};
  // The exact domain of a leaf is the active branch. In that domain
  // g+1 vanishes. A product of g+1 with any Boolean function also vanishes.
  p=specialize(p,as);
  if(p.empty()||p==one)return {true,p,{}};
  vector<pair<F,u32>> cols;cols.reserve(1200);
  vector<u32> cl(recent.begin(),recent.end());sort(cl.begin(),cl.end());cl.erase(unique(cl.begin(),cl.end()),cl.end());
  vector<u32> keep;
  // Current physical columns: use actual classical values, no extra
  // assumptions on the input/measurement distribution.
  cols.push_back({one,0});
  for(u32 j:cl){
   F v=specialize(getb(j),as);
   if(v.empty()||v==one)continue;
   if(v==p)return {true,{901},vector<u32>{j}};
   cols.push_back({move(v),901+(u32)keep.size()});keep.push_back(j);
  }
  if(quantum)for(u32 j=0;j<q.size();j++)if(j!=forbidden){
   F v=specialize(q[j],as);if(v.empty()||v==one)continue;
   if(v==p)return {true,{j+1},{}};
   if(xo(v,one)==p)return {true,{0,j+1},{}};
   cols.push_back({move(v),j+1});
  }
  vector<F> ideals;
  auto addIdeal=[&](const F&f){
   if(f.empty()||f==one||f.size()>32)return;
   F r=specialize(xo(f,one),as);if(r.empty())return;
   if(r==one){ideals.push_back(one);return;}
   ideals.push_back(r);
   for(auto &z:factors0)if(z.size()<=32){F x=specialize(A.prod(r,z),as);if(!x.empty())ideals.push_back(move(x));}
  };
  for(auto &f:frames)addIdeal(f.g);addIdeal(g);
  unordered_set<u32> support;
  for(auto&[f,j]:cols)for(u32 x:f)support.insert(x);
  for(auto&f:ideals)for(u32 x:f)support.insert(x);
  for(u32 x:p)if(!support.count(x)){filtered++;return {};}
  unordered_map<u32,Row> rows;rows.reserve(cols.size()+ideals.size());
  auto reduce=[&](F&f,F&c){
   while(!f.empty()){
    auto it=rows.find(f.back());if(it==rows.end())break;
    f=xo(f,it->second.f);c=xo(c,it->second.coef);
    if(f.size()>8192||c.size()>128)return false;
   }return true;
  };
  vector<F> kernel;
  auto insert=[&](F f,F c){
   if(!reduce(f,c))return;
   if(!f.empty()){u32 j=f.back();rows.emplace(j,Row{move(f),move(c)});}
   else if(!c.empty())kernel.push_back(move(c));
  };
  for(auto &v:ideals)insert(v,{});
  // Minimize emitted Clifford cost by preferring shorter columns.
  // Exact pivot elimination chooses a time-dependent live basis.
  stable_sort(cols.begin(),cols.end(),[](auto&a,auto&b){return a.first.size()<b.first.size();});
  for(auto &[f,j]:cols)insert(f,{j});
  maxBasis=max<u64>(maxBasis,rows.size());
  F c;if(!reduce(p,c)||!p.empty())return {};
  // #584-style adaptive affine subspace selection. Dependencies are
  // exact zero representations; choose the least-cost leaf basis.
  sort(kernel.begin(),kernel.end(),[](const F&a,const F&b){return make_tuple(a.size(),a)<make_tuple(b.size(),b);});
  if(kernel.size()<=12){
   F best=c,now=c;unsigned prev=0;
   for(unsigned i=1;i<(1u<<kernel.size());i++){
    unsigned gray=i^(i>>1),diff=gray^prev;now=xo(now,kernel[__builtin_ctz(diff)]);prev=gray;
    if(now.size()<best.size())best=now;
   }c=move(best);
  }else{
   for(int pass=0;pass<4;pass++){bool improved=false;
    for(auto &z:kernel){F a=xo(c,z);if(a.size()<c.size()){c=move(a);improved=true;}}
    if(!improved)break;
   }
  }
  solves++;maxSupport=max<u64>(maxSupport,c.size());
  return {true,move(c),move(keep)};
 }
 KOp strip(KOp o){o.hascond=false;o.op=o.base;o.cond=0;return o;}
 vector<KOp> wrap(KOp o,vector<KOp> r){
  if(o.hascond&&!r.empty()){r.insert(r.begin(),withcond(plain(OP_POP),o.cond));r.push_back(plain(OP_POP));}return r;
 }
 vector<KOp> lower(const Representation&r,KOp old,u32 t,bool ph,optional<u32> multiplier={}){
  assert(r.ok);vector<KOp> out;
  for(u32 j:r.coeff){
   KOp op;
   if(!j){
    if(multiplier)op=ph?plain(OP_Z,*multiplier):plain(OP_CX,*multiplier,t);
    else op=ph?plain(OP_Z,t):plain(OP_X,t);
   }else if(j<=900){
    assert(!multiplier);
    u32 u=j-1;
    if(ph)op=u==t?plain(OP_Z,t):plain(OP_CZ,u,t);
    else {assert(u!=t);op=plain(OP_CX,u,t);}
   }else{
    u32 bit=r.classical.at(j-901);
    if(multiplier)op=ph?plain(OP_CZ,*multiplier,t):plain(OP_CX,*multiplier,t);
    else op=ph?plain(OP_Z,t):plain(OP_X,t);
    op=withcond(op,bit);
   }
   // Constant for a classical-factor product still uses the other factor.
   if(!j&&multiplier&&ph)op=plain(OP_CZ,*multiplier,t);
   out.push_back(op);
  }
  return wrap(old,move(out));
 }
 void patch(u64 i,KOp o,vector<KOp> r,const char*type){
  assert(r.size()<1024);assert(writer.patches.emplace(i,r).second);
  opsAdded+=r.size();if(o.base==OP_CCX)ccx++;else ccz++;
  cout<<"DAG_REWRITE "<<i<<" op "<<int(o.base)<<" method "<<type<<" lower_ops "<<r.size()<<" depth "<<frames.size()<<"\n";
 }
 void optimize(u64 i,KOp o,const F&g){
  u32 w[3]={o.q[0],o.q[1],o.q[2]};bool ph=o.base==OP_CCZ;
  if(g.empty()){dead++;return;}
  optional<vector<KOp>> best;string type;
  auto offer=[&](vector<KOp> r,string s){if(!best||r.size()<best->size()){best=move(r);type=move(s);}};
  int n=ph?3:1;
  for(int j=0;j<n;j++){
   u32 a=ph?w[(j+1)%3]:w[0],b0=ph?w[(j+2)%3]:w[1],t=ph?w[j]:w[2];
   u32 before=A.next;F p=A.prod(q[a],q[b0]);
   // A newly allocated atom cannot be in the span of earlier columns
   // unless an active guard allows a specialization or ideal relation.
   bool freshAtom=!p.empty()&&p.back()>=before;
   if(!freshAtom||!frames.empty()||g!=one){
    auto r=solve(p,ph?0xffffffffu:t,true,g,{q[a],q[b0]});
    if(r.ok)offer(lower(r,o,t,ph),"live_rank");
   }else filtered++;
   if(best&&best->empty())break;
   for(int k=0;k<2;k++){
    u32 c=k?b0:a,other=k?a:b0;
    auto f=solve(q[c],0xffffffffu,false,g,{q[c],q[other]});
    if(f.ok)offer(lower(f,o,t,ph,other),"classical_factor");
   }
  }
  if(best){if(type=="classical_factor")classicalFactors++;else spanRank++;patch(i,o,move(*best),type.c_str());}
 }
 void scan(){
  KDec d(k);KOp o;
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;u32 a=o.q[0],z=o.q[1],t=o.q[2];
   if(frames.empty()&&i-lastCut>=period)cut(i);
   if(op==OP_POP){if(o.hascond)push(o.cond);else pop();continue;}
   if(inactive())continue;
   F g=o.hascond?guard(o.cond):one;if(g.empty())continue;
   if(op==OP_CCX||op==OP_CCZ)optimize(i,o,g);
   auto toggle=[&](u32 j,const F&v){setq(j,A.addq(q[j],A.prod(g,v)));};
   switch(op){
    case OP_X:toggle(a,one);break;
    case OP_CX:toggle(z,q[a]);break;
    case OP_CCX:toggle(t,A.prod(q[a],q[z]));break;
    case OP_SWAP:{F v=q[a],u=q[z];setq(a,A.choose(g,v,u));setq(z,A.choose(g,u,v));break;}
    case OP_CSWAP:{F v=A.prod(g,A.prod(q[a],A.addq(q[z],q[t])));setq(z,A.addq(q[z],v));setq(t,A.addq(q[t],v));break;}
    case OP_R:case OP_HMR:
     setq(a,A.choose(g,q[a],zero));if(op==OP_HMR){hmr++;F v=getb(o.bit);setb(o.bit,A.choose(g,v,A.fresh()));}break;
    case OP_BS0:{F v=getb(o.bit);setb(o.bit,A.choose(g,v,zero));break;}
    case OP_BS1:{F v=getb(o.bit);setb(o.bit,A.choose(g,v,one));break;}
    case OP_BINV:{F v=getb(o.bit);setb(o.bit,A.addq(v,g));break;}
    case OP_NEG:case OP_Z:case OP_CZ:case OP_CCZ:break;
    default:abort();
   }
  }
  assert(frames.empty());
  cout<<"DAG_SCAN ops "<<k.nops<<" cuts "<<cuts<<" queries "<<queries<<" filtered "<<filtered<<" rank_solves "<<solves<<" max_basis "<<maxBasis<<" max_support "<<maxSupport<<" CCX_removed "<<ccx<<" CCZ_removed "<<ccz<<" classical_factor "<<classicalFactors<<" live_rank "<<spanRank<<" static_saved "<<ccx+ccz<<" replacement_ops "<<opsAdded<<" overflow "<<A.overflow<<"\n"<<flush;
 }
};
int main(int ac,char**av){
 assert(ac==6);Kmb k;k.load(av[1]);assert(k.nq==900);
 LiveDAG p(k,stoul(av[3]),stoul(av[4]),stoull(av[5]));p.scan();p.writer.write(av[2]);
}
