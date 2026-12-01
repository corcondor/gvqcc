// SPDX-License-Identifier: Apache-2.0
// Exact classical-coefficient phase forest on the byte-pinned q36c tape.
// Original Syed Asad Ali et al. / Konrad and Apache-2.0 NOTICE retained.
#define main old_rank_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
struct Leaf{
 u64 i;KOp op;array<F,3> f;vector<u64> scope;
};
struct Member{
 const Leaf* l;u32 extra;bool flip;int correction;
};
static bool prefix(const vector<u64>&a,const vector<u64>&b){
 return a.size()<=b.size()&&equal(a.begin(),a.end(),b.begin());
}
static int correction(const Leaf&l,const F&a,const F&b,const F&u){
 vector<F> x(l.f.begin(),l.f.end());
 int A=chart(a,x),B=chart(b,x),U=chart(u,x);
 if(A<0||B<0||U<0)return -1;
 vector<int> d(8);
 for(int t=0;t<8;t++)d[t]=(t==7)^(ev(A,t,3)&&ev(B,t,3)&&ev(U,t,3));
 return poly(d,3,2);
}
struct Forest{
 Kmb&k;Opt writer;Algebra A;vector<F> q,b,scope{one};vector<u64> ids;
 deque<Leaf> storage;map<vector<F>,vector<pair<const Leaf*,int>>> planes;
 set<u64> used;u64 ccx=0,ccz=0,hmr=0,groups=0,leaves=0,physicalPaid=0,probes=0;
 Forest(Kmb&kk,size_t cap):k(kk),writer(kk,true,cap),A(cap),q(k.nq),b(k.nb){
  for(auto &[n,v]:k.regs)for(u32 j:v){j&=0x7fffffff;if(n[0]=='S')q[j]=A.fresh();else if(n[0]=='E')b[j]=A.fresh();}
 }
 F guard(u32 c){return c>>31?A.add(b[c&0x7fffffff],one):b[c&0x7fffffff];}
 u32 fresh(){
  u32 z=k.nb+writer.scratch++;
  assert(z<((1U<<30)/1536));
  writer.init.push_back(bitgate(plain(OP_BS0),OP_BS0,z));return z;
 }
 void emit(vector<KOp>&r,KOp o){r.push_back(o);}
 void reset(vector<KOp>&r,u32 bit){r.push_back(bitgate(plain(OP_BS0),OP_BS0,bit));}
 void onebit(vector<KOp>&r,u32 bit,u32 c){r.push_back(withcond(bitgate(plain(OP_BS1),OP_BS1,bit),c));}
 void zeroif(vector<KOp>&r,u32 bit,u32 c){r.push_back(withcond(bitgate(plain(OP_BS0),OP_BS0,bit),c));}
 vector<Member> findMembers(const Leaf&l,int pivot,u32&pa,u32&pb){
  int x=(pivot+1)%3,y=(pivot+2)%3;
  pa=l.op.q[x];pb=l.op.q[y];
  auto p=basis({l.f[x],l.f[y]});if(p.size()!=2)return {};
  vector<Member> r;auto it=planes.find(p);
  if(it!=planes.end()){
   // Map exact current physical forms, keeping the least physical wire.
   map<F,u32> live;
   for(u32 j=0;j<q.size();j++)if(j!=pa&&j!=pb&&!q[j].empty()&&q[j]!=one)live.try_emplace(q[j],j);
   for(auto z=it->second.rbegin();z!=it->second.rend()&&r.size()<23;z++){
    auto [old,e]=*z;if(used.count(old->i)||!prefix(l.scope,old->scope))continue;probes++;
    auto h=live.find(old->f[e]);bool flip=false;
    if(h==live.end()){h=live.find(xo(old->f[e],one));flip=true;}
    if(h==live.end())continue;
    int a=correction(*old,l.f[x],l.f[y],q[h->second]);
    if(a<0)continue;
    r.push_back({old,h->second,flip,a});
   }
  }
  r.push_back({&l,l.op.q[pivot],false,0});
  return r;
 }
 void commit(const Leaf&last,const vector<Member>&members,u32 a,u32 c){
  assert(members.size()>=2);
  // Every leaf is replaced by its exact lower-degree correction and a
  // classical XOR of the original guard. At the sink, at most ONE cubic
  // gate is executed regardless of the number of simultaneously active
  // leaves. This strictly generalizes a two-gate exclusive mux.
  map<u32,u32> g;
  for(auto&m:members)if(!g.count(m.extra))g[m.extra]=fresh();
  assert(g.size()>=1);
  vector<KOp> sink;
  for(auto&m:members){
   auto &l=*m.l;assert(used.insert(l.i).second);
   vector<u32> w(l.op.q,l.op.q+3);
   auto r=writer.lower(l.op,m.correction,w,true);
   r.push_back(bitgate(l.op,OP_BINV,g.at(m.extra)));
   if(l.i==last.i)sink=move(r);
   else assert(writer.patches.emplace(l.i,move(r)).second);
  }
  if(g.size()==1){
   auto [w,bit]=*g.begin();sink.push_back(withcond(plain(OP_CCZ,a,c,w),bit));
  }else{
   u32 seen=fresh(),sel=fresh();reset(sink,seen);
   for(auto [w,bit]:g){
    reset(sink,sel);onebit(sink,sel,bit);zeroif(sink,sel,seen);onebit(sink,seen,bit);
    sink.push_back(withcond(plain(OP_POP),sel));
    for(auto [u,b]:g)if(u!=w)sink.push_back(withcond(plain(OP_CX,u,w),b));
    sink.push_back(plain(OP_CCZ,a,c,w));
    for(auto [u,b]:g)if(u!=w)sink.push_back(withcond(plain(OP_CX,u,w),b));
    sink.push_back(plain(OP_POP));
   }
   reset(sink,seen);reset(sink,sel);
  }
  for(auto [w,bit]:g)reset(sink,bit);
  assert(writer.patches.emplace(last.i,move(sink)).second);
  groups++;leaves+=members.size();physicalPaid+=g.size();
  cout<<"PHASE_GROUP pivot "<<last.i<<" members "<<members.size()<<" unique_extras "<<g.size()<<" lexical_depth "<<last.scope.size()<<" prior";
  for(auto&m:members)cout<<" "<<m.l->i;cout<<"\n";
 }
 void search(u64 i,KOp o){
  Leaf l{i,o,{q[o.q[0]],q[o.q[1]],q[o.q[2]]},ids};
  if(basis({l.f[0],l.f[1],l.f[2]}).size()!=3)return;
  vector<Member> best;u32 a=0,b0=0;
  for(int p=0;p<3;p++){
   u32 x,y;auto m=findMembers(l,p,x,y);
   if(m.size()>best.size()){best=move(m);a=x;b0=y;}
  }
  if(best.size()>=2){commit(l,best,a,b0);return;}
  storage.push_back(move(l));auto *s=&storage.back();
  for(int p=0;p<3;p++){
   auto key=basis({s->f[(p+1)%3],s->f[(p+2)%3]});
   planes[key].push_back({s,p});
  }
 }
 void scan(){
  KDec d(k);KOp o;while(d.next(o)){
   u64 i=d.i-1;int op=o.base;u32 a=o.q[0],z=o.q[1],t=o.q[2];
   if(op==OP_POP){
    if(o.hascond){scope.push_back(A.prod(scope.back(),guard(o.cond)));ids.push_back(i);}
    else{assert(scope.size()>1);scope.pop_back();ids.pop_back();}continue;
   }
   F g=scope.back();if(o.hascond)g=A.prod(g,guard(o.cond));
   ccx+=op==OP_CCX;ccz+=op==OP_CCZ;hmr+=op==OP_HMR;
   if(g.empty())continue;
   if(op==OP_CCZ){assert(a!=z&&a!=t&&z!=t);search(i,o);}
   switch(op){
    case OP_X:q[a]=A.add(q[a],g);break;
    case OP_CX:q[z]=A.add(q[z],A.prod(g,q[a]));break;
    case OP_CCX:q[t]=A.add(q[t],A.prod(g,A.prod(q[a],q[z])));break;
    case OP_SWAP:{F v=q[a];q[a]=A.sel(g,q[a],q[z]);q[z]=A.sel(g,q[z],v);break;}
    case OP_CSWAP:{F v=A.prod(A.prod(g,q[a]),A.add(q[z],q[t]));q[z]=A.add(q[z],v);q[t]=A.add(q[t],v);break;}
    case OP_R:case OP_HMR:q[a]=A.sel(g,q[a],zero);if(op==OP_HMR)b[o.bit]=A.sel(g,b[o.bit],A.fresh());break;
    case OP_BS0:b[o.bit]=A.sel(g,b[o.bit],zero);break;
    case OP_BS1:b[o.bit]=A.sel(g,b[o.bit],one);break;
    case OP_BINV:b[o.bit]=A.add(b[o.bit],g);break;
    case OP_NEG:case OP_Z:case OP_CZ:case OP_CCZ:break;
    default:abort();
   }
  }
  assert(ids.empty());
  cout<<"PHASE_FOREST_SCAN ops "<<k.nops<<" CCX "<<ccx<<" CCZ "<<ccz<<" HMR "<<hmr<<" groups "<<groups<<" leaves "<<leaves<<" static_CCZ_saved "<<leaves-physicalPaid<<" probes "<<probes<<" scratch "<<writer.scratch<<" overflow "<<A.overflow<<"\n"<<flush;
 }
};
int main(int ac,char**av){assert(ac==4);Kmb k;k.load(av[1]);assert(k.nq==900);Forest f(k,stoul(av[3]));f.scan();f.writer.write(av[2]);}
