// SPDX-License-Identifier: Apache-2.0
// Joint synthesis of commuting nonlinear updates in a transported affine frame.
// Original q36c donor credits/NOTICE retained. No extra quantum or classical bits.
#define main prior_rank_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <bitset>
#include <unordered_map>
#include <random>
using B=bitset<900>;
struct AForm{B v;bool c=false;};
struct Term{u64 at;B d;AForm a,b;};
struct Row{B x,y;};
int pivot(const B&x){assert(x.any());return x._Find_first();}
B unit(int i){B b;b.set(i);return b;}
bool parity(const B&x){return x.count()&1;}
bool dot(const B&x,const B&y){return parity(x&y);}
bool val(const AForm&x,const B&s){return dot(x.v,s)^x.c;}
bool valid(const Term&t){return t.d.any()&&!dot(t.a.v,t.d)&&!dot(t.b.v,t.d);}
bool independent(const Term&a,const Term&b){
 return !dot(a.a.v,b.d)&&!dot(a.b.v,b.d)&&!dot(b.a.v,a.d)&&!dot(b.b.v,a.d);
}
// Sum of outer products is invariant at each pivot step.
// The second reduction makes both factor sets independent (true matrix rank).
vector<Row> reduceRows(const vector<Row>&rows){
 array<int,900> where;where.fill(-1);vector<Row> ret;
 for(auto s:rows){
  if(s.y.none())continue;
  while(s.x.any()){
   int p=pivot(s.x),j=where[p];
   if(j<0){where[p]=ret.size();ret.push_back(move(s));break;}
   s.x^=ret[j].x;ret[j].y^=s.y;
  }
 }
 ret.erase(remove_if(ret.begin(),ret.end(),[](const Row&r){return r.y.none();}),ret.end());return ret;
}
vector<Row> rankFactor(const vector<Row>&rows){
 auto a=reduceRows(rows);for(auto&r:a)swap(r.x,r.y);
 a=reduceRows(a);for(auto&r:a)swap(r.x,r.y);return a;
}
struct Synth{
 vector<KOp> ops;u64 paid=0;
 void x(int t){ops.push_back(plain(OP_X,t));}
 void cx(int a,int b){assert(a!=b);ops.push_back(plain(OP_CX,a,b));}
 void ccx(int a,int b,int t){assert(a!=b&&a!=t&&b!=t);ops.push_back(plain(OP_CCX,a,b,t));paid++;}
 void undo(size_t start,size_t end){for(size_t j=end;j>start;j--){auto g=ops[j-1];ops.push_back(g);}}
 int align(B d,AForm&a,AForm&b){
  int t=pivot(d);assert(!dot(d,a.v)&&!dot(d,b.v));
  for(size_t j=d._Find_first();j<900;j=d._Find_next(j))if((int)j!=t)cx(t,j);
  // The dirty fanout sends direction d to e_t. Pulling back a control
  // changes only its coefficient of t, which is zero by orthogonality.
  a.v.reset(t);b.v.reset(t);return t;
 }
 void addForm(AForm a,int t){
  assert(!a.v[t]);if(a.c)x(t);
  for(size_t j=a.v._Find_first();j<900;j=a.v._Find_next(j))cx(j,t);
 }
 void setForm(AForm a,int t){
  assert(a.v[t]);if(a.c)x(t);
  for(size_t j=a.v._Find_first();j<900;j=a.v._Find_next(j))if((int)j!=t)cx(j,t);
 }
 void linear(B d,AForm a){
  if(d.none()||(!a.c&&a.v.none()))return;
  size_t st=ops.size();AForm z{};int t=align(d,a,z);size_t end=ops.size();
  addForm(a,t);undo(st,end);
 }
 void product(B d,AForm a,AForm b){
  if(d.none())return;
  if(a.v.none()){if(a.c)linear(d,b);return;}
  if(b.v.none()){if(b.c)linear(d,a);return;}
  if(a.v==b.v){if(a.c==b.c)linear(d,a);return;}
  size_t st=ops.size();int t=align(d,a,b);
  // Choose an a pivot not occurring in b. The b-form is unchanged
  // when the a-form is synthesized in its dirty pivot.
  B diff=a.v&~b.v;if(diff.none()){swap(a,b);diff=a.v&~b.v;}
  int i=pivot(diff),j=pivot(b.v);assert(i!=j&&i!=t&&j!=t);
  setForm(a,i);setForm(b,j);size_t end=ops.size();ccx(i,j,t);undo(st,end);
 }
};
struct Group{
 B common;vector<int> ids;vector<Row> factors;int gain=0;
};
Group getGroup(const B&l,const vector<int>&ids,const vector<Term>&t){
 Group g;g.common=l;g.ids=ids;vector<Row> rs;
 for(int j:ids){auto&s=t[j];B r;
  if(l==s.a.v)r=s.b.v;
  else if(l==s.b.v||l==(s.a.v^s.b.v))r=s.a.v;
  else abort();
  rs.push_back({r,s.d});
 }
 g.factors=rankFactor(rs);
 g.gain=int(ids.size())-int(g.factors.size());return g;
}
AForm correction(const B&l,const Term&t){
 AForm f{};
 if(t.a.c)f.v^=t.b.v;if(t.b.c)f.v^=t.a.v;f.c=t.a.c&&t.b.c;
 // (u+v)u=uv+u over GF(2).
 if(l==(t.a.v^t.b.v))f.v^=t.a.v;
 return f;
}
struct Plan{
 Synth s;u64 groups=0,large=0,maxsize=0;
};
Plan plan(const vector<Term>&terms){
 Plan p;vector<bool> used(terms.size());
 // Group by any of the three lines of the two-dimensional control span.
 // Select by actual matrix rank, not the number of identical gate pairs.
 for(;;){
  vector<pair<B,vector<int>>> candidates;unordered_map<B,size_t> by;
  for(size_t j=0;j<terms.size();j++)if(!used[j]){
   auto&t=terms[j];array<B,3> keys{t.a.v,t.b.v,t.a.v^t.b.v};
   for(const B&l:keys){
    if(l.none())continue;
    auto [it,newkey]=by.emplace(l,candidates.size());
    if(newkey)candidates.push_back({l,{}});
    candidates[it->second].second.push_back(j);
   }
  }
  Group best;
  for(auto &[l,ids]:candidates)if(ids.size()>=2){
   auto g=getGroup(l,ids,terms);
   if(g.gain>best.gain||(g.gain==best.gain&&g.gain>0&&g.ids.size()>best.ids.size()))best=move(g);
  }
  if(best.gain<=0)break;
  p.groups++;p.large+=best.ids.size()>=3;p.maxsize=max<u64>(p.maxsize,best.ids.size());
  for(auto&r:best.factors)p.s.product(r.y,{best.common,false},{r.x,false});
  for(int j:best.ids){
   auto&t=terms[j];assert(!used[j]);used[j]=true;
   p.s.linear(t.d,correction(best.common,t));
  }
 }
 for(size_t j=0;j<terms.size();j++)if(!used[j]){
  auto&t=terms[j];p.s.product(t.d,t.a,t.b);
 }
 return p;
}
struct Pool{
 Kmb&k;Opt writer;vector<Term> pending;B U,D;
 map<u64,vector<KOp>> before;set<u64> removed;
 size_t limit;u64 horizon,blocks=0,tested=0,groups=0,large=0,maxsize=0,maxPending=0,saving=0,added=0;
 Pool(Kmb&kk,size_t cap,u64 w):k(kk),writer(kk,false,32),limit(cap),horizon(w){assert(cap>=2);}
 void refresh(){U.reset();D.reset();for(auto&t:pending){U|=t.a.v|t.b.v;D|=t.d;}}
 void flush(u64 at){
  if(pending.size()>=2){
   blocks++;tested+=pending.size();maxPending=max<u64>(maxPending,pending.size());
   // A quick necessary check: at least two share a homogeneous factor.
   unordered_map<B,int> count;bool repeat=false;
   for(auto&t:pending)for(auto l:array<B,3>{t.a.v,t.b.v,t.a.v^t.b.v})if(++count[l]>=2)repeat=true;
   if(repeat){
    auto p=plan(pending);
    if(p.s.paid<pending.size()&&p.s.ops.size()<200000&&k.nops+added+p.s.ops.size()<499000000){
     for(auto&t:pending)assert(removed.insert(t.at).second);
     assert(!before.count(at));before.emplace(at,move(p.s.ops));
     u64 delta=pending.size()-p.s.paid;saving+=delta;added+=before[at].size();
     groups+=p.groups;large+=p.large;maxsize=max(maxsize,p.maxsize);
     cout<<"POOL_ACCEPT first "<<pending.front().at<<" boundary "<<at<<" old "<<pending.size()<<" new "<<p.s.paid<<" rank_groups "<<p.groups<<" large_groups "<<p.large<<" max_group "<<p.maxsize<<" emitted_ops "<<before[at].size()<<"\n";
    }
   }
  }
  pending.clear();U.reset();D.reset();
 }
 void add(KOp o,u64 i){
  Term t{i,unit(o.q[2]),{unit(o.q[0]),false},{unit(o.q[1]),false}};
  assert(valid(t));pending.push_back(t);U|=t.a.v|t.b.v;D|=t.d;
 }
 void scan(){
  KDec d(k);KOp o;int depth=0;u64 ccx=0;
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;u32 a=o.q[0],b=o.q[1],t=o.q[2];
   if(!pending.empty()&&(i-pending.front().at>horizon||pending.size()>=limit||i==k.nops-1))flush(i);
   if(op==OP_POP){
    flush(i);if(o.hascond)depth++;else{assert(depth>0);depth--;}continue;
   }
   if(op==OP_CCX){
    ccx++;assert(a!=b&&a!=t&&b!=t);
    if(D[a]||D[b]||U[t])flush(i);
    if(!o.hascond&&i!=k.nops-1)add(o,i);
    continue;
   }
   if(pending.empty())continue;
   switch(op){
    case OP_X:
     if(U[a]){
      if(o.hascond)flush(i);
      else for(auto&t:pending){if(t.a.v[a])t.a.c=!t.a.c;if(t.b.v[a])t.b.c=!t.b.c;}
     }break;
    case OP_CX:
     if(U[b]||D[a]){
      if(o.hascond)flush(i);
      else{
       for(auto&t:pending){if(t.d[a])t.d.flip(b);if(t.a.v[b])t.a.v.flip(a);if(t.b.v[b])t.b.v.flip(a);}refresh();
      }
     }break;
    case OP_SWAP:
     if(U[a]||U[b]||D[a]||D[b]){
      if(o.hascond)flush(i);
      else{for(auto&t:pending)for(B*z:{&t.d,&t.a.v,&t.b.v})if((*z)[a]!=(*z)[b]){z->flip(a);z->flip(b);}refresh();}
     }break;
    case OP_Z:if(D[a])flush(i);break;
    case OP_CZ:if(D[a]||D[b])flush(i);break;
    case OP_CCZ:if(D[a]||D[b]||D[t])flush(i);break;
    case OP_HMR:case OP_R:if(D[a]||U[a])flush(i);break;
    case OP_CSWAP:if(D[a]||D[b]||D[t]||U[b]||U[t])flush(i);break;
    case OP_NEG:case OP_BS0:case OP_BS1:case OP_BINV:break;
    default:abort();
   }
  }
  assert(depth==0);assert(pending.empty());
  cout<<"POOL_SCAN ops "<<k.nops<<" ccx "<<ccx<<" blocks "<<blocks<<" tested_terms "<<tested<<" max_pending "<<maxPending<<" accepted_groups "<<groups<<" multi_term_groups "<<large<<" max_group "<<maxsize<<" static_saved "<<saving<<" emitted_ops "<<added<<"\n"<<std::flush;
 }
 void save(const char*path){
  KDec d(k);KOp o;while(d.next(o)){
   u64 i=d.i-1;auto it=before.find(i);bool del=removed.count(i);
   if(it==before.end()&&!del)continue;
   vector<KOp> v;if(it!=before.end())v=move(it->second);
   if(!del)v.push_back(o);writer.patches.emplace(i,move(v));
  }
  writer.write(path);
 }
};
void simulate(B&x,const vector<KOp>&ops){
 for(auto o:ops){
  if(o.base==OP_X)x.flip(o.q[0]);
  else if(o.base==OP_CX){if(x[o.q[0]])x.flip(o.q[1]);}
  else if(o.base==OP_CCX){if(x[o.q[0]]&&x[o.q[1]])x.flip(o.q[2]);}
  else abort();
 }
}
void selftest(){
 mt19937 g(261202);u64 checks=0,gains=0,multi=0;
 for(int n=0;n<500;n++){
  vector<Term> ts;
  if(n==0){
   ts={{0,unit(4),{unit(0),false},{unit(1),false}},
       {1,unit(5),{unit(0),false},{unit(2),false}},
       {2,unit(4),{unit(0),false},{unit(2),false}},
       {3,unit(5),{unit(0),false},{unit(1),false}}};
  }else for(unsigned j=0;j<3+(g()%12);j++){
   B a(g()%15+1),b(g()%15+1);if(a==b)b^=unit(0);if(b.none())b=unit(1);
   if(a==b)b^=unit(2);
   B d((g()%7+1)<<4);
   ts.push_back({j,d,{a,bool(g()%2)},{b,bool(g()%2)}});
  }
  for(auto&t:ts)assert(valid(t)&&t.a.v.any()&&t.b.v.any()&&t.a.v!=t.b.v);
  for(auto&a:ts)for(auto&b:ts)assert(independent(a,b));
  auto p=plan(ts);assert(p.s.paid<=ts.size());
  if(n==0)assert(p.s.paid==1&&p.large==1);
  gains+=p.s.paid<ts.size();multi+=p.large;
  for(unsigned x=0;x<128;x++){
   B a(x),b(x);
   for(auto&t:ts)if(val(t.a,a)&&val(t.b,a))a^=t.d;
   simulate(b,p.s.ops);assert(a==b);checks++;
  }
 }
 cout<<"POOL_SELFTEST cases "<<checks<<" improved_fixtures "<<gains<<" multi_term_groups "<<multi<<"\n";
}
int main(int ac,char**av){
 if(ac==2&&string(av[1])=="--selftest"){selftest();return 0;}
 assert(ac==5);Kmb k;k.load(av[1]);assert(k.nq==900);
 Pool p(k,stoul(av[3]),stoull(av[4]));p.scan();p.save(av[2]);
}
