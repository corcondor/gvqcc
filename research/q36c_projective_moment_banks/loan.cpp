// SPDX-License-Identifier: Apache-2.0
// Whole-q36c certified phase-cell optimizer and two-boundary affine lending.
// Nonlinear terms are represented by conservative opaque atoms; equality of
// exact atom XOR sets is sound, failed fits are not impossibility proofs.
#define main rank_original_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <bitset>
using namespace std;
constexpr u64 FIRST=99737808,LAST=104715296;
const set<u32> scratch0{15,30,48,81,83,85,97,162,168,261};
struct Cell{u64 l,r;vector<KOp> body;u32 g=0,coin=0;vector<pair<u32,bool>> lits;vector<u64> hm;};
static bool paid(int o){return o==OP_CCX||o==OP_CCZ||o==OP_CSWAP;}
struct Mono{bool zero=false;set<int> x;bool operator==(const Mono&o)const{return zero==o.zero&&x==o.x;}};
static Mono mz(){return {true,{}};}
static Mono times(Mono a,const Mono&b){
 if(a.zero||b.zero)return mz();
 for(int x:b.x){if(a.x.count(-x))return mz();a.x.insert(x);}
 return a;
}
static bool certify(Cell&c){
 array<Mono,900> q;for(int j=0;j<900;j++)q[j]=scratch0.count(j)?mz():Mono{false,{j+1}};
 auto init=q;
 set<set<int>> ph;int cur=0,n=0;
 auto add=[&](Mono x,int coin){if(x.zero)return;if(coin)x.x.insert(coin);auto [it,ok]=ph.insert(x.x);if(!ok)ph.erase(it);};
 for(size_t i=0;i<c.body.size();i++){
  auto&o=c.body[i];u32 a=o.q[0],b=o.q[1],t=o.q[2];
  if(o.base==OP_X){if(o.hascond||q[a].zero||q[a].x.size()!=1)return false;int x=*q[a].x.begin();q[a].x={-x};}
  else if(o.base==OP_CCX){if(o.hascond||!q[t].zero||!scratch0.count(t))return false;q[t]=times(q[a],q[b]);}
  else if(o.base==OP_CCZ){if(o.hascond)return false;add(times(times(q[a],q[b]),q[t]),0);}
  else if(o.base==OP_HMR){if(o.hascond||!scratch0.count(a))return false;if(n&&o.bit!=c.coin)return false;c.coin=o.bit;cur=1000+(++n);add(q[a],cur);q[a]=mz();c.hm.push_back(c.l+i);}
  else if(o.base==OP_CZ){if(!o.hascond||o.cond!=c.coin||!cur)return false;add(times(q[a],q[b]),cur);}
  else if(o.base==OP_R){if(o.hascond||!q[a].zero)return false;}
  else return false;
 }
 if(q!=init||ph.size()!=1||ph.begin()->size()!=13||c.hm.size()!=10)return false;
 for(int x:*ph.begin()){if(abs(x)>900)return false;c.lits.push_back({u32(abs(x)-1),x>0});}
 return true;
}
struct Eq{
 F a;bool rhs;
};
static F xorforms(const F&a,const F&b){return xo(a,b);}
static vector<pair<u32,bool>> independent(const vector<pair<u32,bool>>&lit,const vector<F>&q,bool&zero){
 map<u32,Eq> row;
 vector<pair<u32,bool>> keep;zero=false;
 for(auto [w,rhs]:lit){
  bool original=rhs;
  F f=q[w];if(!f.empty()&&f.front()==0){rhs=!rhs;f.erase(f.begin());}
  while(!f.empty()){
   auto it=row.find(f.back());
   if(it==row.end())break;
   f=xorforms(f,it->second.a);rhs^=it->second.rhs;
  }
  if(f.empty()){if(rhs){zero=true;return {};}}
  else {u32 p=f.back();row.emplace(p,Eq{move(f),rhs});keep.push_back({w,original});}
 }
 return keep;
}
static u64 hmkey=1ULL<<60;
struct Writer{
 Opt out;map<u64,vector<u64>> newkeys;
 u64 removedccx=0,removedccz=0,removedhmr=0,rewritten=0;
 Writer(Kmb&k):out(k,false,64){}
 void patch(const Cell&c,const vector<pair<u32,bool>>&lit,bool zero){
  size_t n=lit.size();vector<KOp> v;vector<u64> keys;
  auto emit=[&](KOp o){v.push_back(o);};
  // bitgate normally accepts no quantum operands; construct HMR manually.
  auto measure=[&](u32 q){KOp o=plain(OP_HMR,q);o.hasbit=true;o.bit=c.coin;emit(o);keys.push_back(hmkey++);};
  vector<u32> a,work(scratch0.begin(),scratch0.end());
  if(!zero){
   for(auto [q,pos]:lit){a.push_back(q);if(!pos)emit(plain(OP_X,q));}
   if(n==0)emit(plain(OP_NEG));
   else if(n==1)emit(plain(OP_Z,a[0]));
   else if(n==2)emit(plain(OP_CZ,a[0],a[1]));
   else if(n==3)emit(plain(OP_CCZ,a[0],a[1],a[2]));
   else{
    size_t m=n-3;u32 prev=a[0];
    vector<pair<u32,u32>> controls;
    for(size_t j=0;j<m;j++){u32 b=a[j+1];controls.push_back({prev,b});emit(plain(OP_CCX,prev,b,work[j]));prev=work[j];}
    emit(plain(OP_CCZ,prev,a[n-2],a[n-1]));
    for(size_t j=m;j-->0;){measure(work[j]);emit(withcond(plain(OP_CZ,controls[j].first,controls[j].second),c.coin));}
   }
   for(size_t j=lit.size();j-->0;)if(!lit[j].second)emit(plain(OP_X,lit[j].first));
  }
  // Retain the externally observable final measurement coin even when the
  // entire predicate disappears. Other local outcomes are phase-cancelled.
  if(keys.empty())measure(work[0]);
  keys.back()=c.hm.back();
  u64 ccx=0,ccz=0,hmr=0;for(auto&o:v){ccx+=o.base==OP_CCX;ccz+=o.base==OP_CCZ;hmr+=o.base==OP_HMR;}
  assert(ccx<=10&&ccz<=1&&hmr<=10);
  assert(ccx+ccz<11);
  removedccx+=10-ccx;removedccz+=1-ccz;removedhmr+=10-hmr;rewritten++;
  out.patches[c.l]=move(v);newkeys[c.l]=move(keys);
  for(u64 j=c.l+1;j<c.r;j++)out.patches[j]={};
  cout<<"CELL_REWRITE "<<c.l<<" original_literals 13 new_literals "<<n<<" zero "<<zero<<" CCX_saved "<<10-ccx<<" CCZ_saved "<<1-ccz<<" HMR_saved "<<10-hmr<<"\n";
 }
 void save(const char*path,const char*mp){
  ofstream m(mp,ios::binary);KDec d(out.k);KOp o;while(d.next(o)){u64 i=d.i-1;auto it=out.patches.find(i);if(it==out.patches.end()){if(o.base==OP_HMR)m.write((char*)&i,8);}else{auto j=newkeys.find(i);if(j!=newkeys.end())for(u64 x:j->second)m.write((char*)&x,8);}}
  m.close();out.write(path);
 }
};
struct Scan{
 Kmb&k;Algebra A;Writer writer;vector<F>q,b,scope{one};vector<u32> guardids;
 vector<Cell> cells;array<bool,900> touched{};vector<F> entry,exit;
 u64 certified=0,rank13=0,rankdrop=0,rankzero=0;
 Scan(Kmb&kk,size_t cap):k(kk),A(cap),writer(kk),q(k.nq),b(k.nb){
  for(auto&[n,ids]:k.regs)for(u32 id:ids){u32 j=id&0x7fffffff;if(n[0]=='S')q[j]=A.fresh();else if(n[0]=='E')b[j]=A.fresh();}
 }
 F guard(u32 i){u32 j=i&0x7fffffff;assert(j<b.size());return i>>31?A.add(b[j],one):b[j];}
 void step(KOp o){
  int op=o.base;u32 a=o.q[0],z=o.q[1],t=o.q[2];
  if(op==OP_POP){if(o.hascond){scope.push_back(A.prod(scope.back(),guard(o.cond)));guardids.push_back(o.cond);}else{assert(scope.size()>1);scope.pop_back();guardids.pop_back();}return;}
  F g=scope.back();if(o.hascond)g=A.prod(g,guard(o.cond));if(g.empty())return;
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
   case OP_Z:case OP_CZ:case OP_CCZ:case OP_NEG:break;
   default:abort();
  }
 }
 void find_cells(){
  // Same physical motif as audit.cpp, now with the original operation records.
  KDec d(k);KOp o;vector<pair<u64,KOp>> run;vector<u32> scopes;
  vector<u32> initial;
  auto flush=[&](){
   if(run.empty())return;int ccx=0,ccz=0,hmr=0;
   for(auto&[i,x]:run){ccx+=x.base==OP_CCX;ccz+=x.base==OP_CCZ;hmr+=x.base==OP_HMR;}
   if(ccx==10&&ccz==1&&hmr==10&&run.front().first>=FIRST&&run.back().first<LAST){
    size_t lo=0,hi=run.size();u32 g;
    if(run[0].second.base==OP_POP&&run[0].second.hascond&&initial.empty()&&run.back().second.base==OP_POP&&!run.back().second.hascond){lo=1;hi--;g=run[0].second.cond;}
    else {assert(initial.size()==1);g=initial[0];}
    Cell c;c.l=run[lo].first;c.r=run[hi-1].first+1;c.g=g;
    for(size_t j=lo;j<hi;j++)c.body.push_back(run[j].second);
    if(!certify(c))throw runtime_error("noncertified root cell");
    cells.push_back(move(c));
   }run.clear();
  };
  while(d.next(o)){
   u64 i=d.i-1;
   if(i>=FIRST&&i<LAST)for(int j=0;j<o.nq;j++)touched[o.q[j]]=true;
   if(i>=LAST){flush();break;}
   if(o.base==OP_CX||o.base==OP_SWAP||o.base==OP_CSWAP){flush();}
   else {if(run.empty())initial=scopes;run.push_back({i,o});if(run.size()>4096)flush();}
   if(o.base==OP_POP){if(o.hascond)scopes.push_back(o.cond);else{assert(!scopes.empty());scopes.pop_back();}}
  }
  assert(cells.size()==4026);cout<<"CERTIFIED_CELLS "<<cells.size()<<"\n";
 }
 // Find an exact affine reconstruction at an independent boundary while
 // excluding the borrowed physical wire. Other opaque atoms are arbitrary.
 static vector<u32> solve(const vector<F>&q,u32 excluded,const F&want,bool&ok){
  using B=bitset<901>;map<u32,pair<F,B>> rows;
  auto reduce=[&](F&f,B&c){while(!f.empty()){auto it=rows.find(f.back());if(it==rows.end())break;f=xo(f,it->second.first);c^=it->second.second;if(f.size()>20000)return false;}return true;};
  for(u32 j=0;j<=900;j++)if(j!=excluded){F f=j==900?one:q[j];if(f.empty())continue;B c;c.set(j);if(reduce(f,c)&&!f.empty()){u32 p=f.back();rows.emplace(p,make_pair(move(f),c));}}
  F f=want;B c;ok=reduce(f,c)&&f.empty();vector<u32> v;
  if(ok){F proof;for(u32 j=0;j<=900;j++)if(c[j]){v.push_back(j);proof=xo(proof,j==900?one:q[j]);}assert(proof==want);}
  return v;
 }
 void scan(){
  find_cells();KDec d(k);KOp o;size_t ci=0;
  while(d.next(o)){
   u64 i=d.i-1;
   if(i==FIRST)entry=q;
   if(i==LAST){exit=q;break;}
   if(ci<cells.size()&&i==cells[ci].l){
    Cell& c=cells[ci++];assert(guardids.size()==1&&guardids[0]==c.g);
    // The separate full-tape constant audit certifies all ten scratch lines
    // at cell entry; the symbolic prefix may overapproximate them.
    // Do not change the scratch data representation: local certificate
    // proves identity on the active branch, inactive branch is untouched.
    bool iszero=false;auto lit=independent(c.lits,q,iszero);
    if(iszero){rankzero++;writer.patch(c,{},true);}
    else if(lit.size()<13){rankdrop++;writer.patch(c,lit,false);}
    else rank13++;
    // Only the last measurement result can affect the following circuit.
    F g=scope.back();b[c.coin]=A.sel(g,b[c.coin],A.fresh());
    while(d.i<c.r){assert(d.next(o));}
   }else step(o);
  }
  assert(ci==cells.size()&&entry.size()==900&&exit.size()==900);
  u64 untouched=0,borrow=0;
  for(u32 j=0;j<900;j++)if(!touched[j]){
   untouched++;bool a=false,z=false;
   auto p=solve(entry,j,entry[j],a),r=solve(exit,j,entry[j],z);
   if(a&&z){borrow++;cout<<"TWO_BOUNDARY_HOST "<<j<<" entry_support "<<p.size()<<" exit_support "<<r.size()<<"\n";}
  }
  cout<<"ROOT_RANK_SCAN rank13 "<<rank13<<" rank_drop "<<rankdrop<<" inconsistent "<<rankzero<<" untouched "<<untouched<<" exact_borrow_hosts "<<borrow<<" overflow "<<A.overflow<<"\n";
  cout<<"ROOT_REWRITE saved_CCX "<<writer.removedccx<<" saved_CCZ "<<writer.removedccz<<" saved_HMR "<<writer.removedhmr<<" rewritten "<<writer.rewritten<<"\n"<<flush;
 }
};


#include <unordered_set>
// A linear expression in available quantum/classical coordinates and
// one-level quadratic products of such coordinates. All eliminations
// use the exact formal XOR sets, including constants.
using Expr=vector<u32>;
constexpr u32 CBASE=1000,PBASE=1000000;
struct Elim{
 struct Row{F f;Expr e;};
 unordered_map<u32,Row> rows;
 bool reduce(F&f,Expr&e,size_t cap=256)const{
  F rem;
  while(!f.empty()){
   auto it=rows.find(f.back());if(it==rows.end()){rem.push_back(f.back());f.pop_back();continue;}
   f=xo(f,it->second.f);e=xo(e,it->second.e);
   if(e.size()>cap||f.size()+rem.size()>4096)return false;
  }reverse(rem.begin(),rem.end());f=move(rem);return true;
 }
 bool insert(F f,Expr e,size_t cap=256){
  if(!reduce(f,e,cap)||f.empty())return false;
  auto j=f.back();rows.emplace(j,Row{move(f),move(e)});return true;
 }
 bool solve(F f,Expr&e)const{e.clear();return reduce(f,e)&&f.empty();}
};
struct Prod{u32 atom;Pair p;};
struct Snap{vector<F> q,b;};
struct LoanScan:Scan{
 unordered_map<u32,Pair> prov;
 explicit LoanScan(Kmb&k):Scan(k,128){}
 F mul(const F&a,const F&b,bool keep){
  F r=A.prod(a,b);
  if(keep&&!a.empty()&&!b.empty()&&a!=one&&b!=one){
   F x=lin(a),y=lin(b);
   if(!x.empty()&&!y.empty()&&x!=y){
    if(y<x)swap(x,y);
    Pair p{x,y};auto i=A.memo.find(p);
    if(i!=A.memo.end()&&prov.size()<1800000)prov.try_emplace(i->second,move(p));
   }
  }return r;
 }
 void step2(KOp o,bool targetHistory){
  int op=o.base;u32 a=o.q[0],z=o.q[1],t=o.q[2];
  if(op==OP_POP){if(o.hascond){scope.push_back(A.prod(scope.back(),guard(o.cond)));guardids.push_back(o.cond);}else{assert(scope.size()>1);scope.pop_back();guardids.pop_back();}return;}
  F g=scope.back();if(o.hascond)g=mul(g,guard(o.cond),false);if(g.empty())return;
  switch(op){
   case OP_X:q[a]=A.add(q[a],g);break;
   case OP_CX:q[z]=A.add(q[z],mul(g,q[a],targetHistory));break;
   case OP_CCX:q[t]=A.add(q[t],mul(g,mul(q[a],q[z],true),true));break;
   case OP_SWAP:{F v=q[a];q[a]=A.sel(g,q[a],q[z]);q[z]=A.sel(g,q[z],v);break;}
   case OP_CSWAP:{F v=mul(mul(g,q[a],true),A.add(q[z],q[t]),true);q[z]=A.add(q[z],v);q[t]=A.add(q[t],v);break;}
   case OP_R:case OP_HMR:q[a]=A.sel(g,q[a],zero);if(op==OP_HMR)b[o.bit]=A.sel(g,b[o.bit],A.fresh());break;
   case OP_BS0:b[o.bit]=A.sel(g,b[o.bit],zero);break;
   case OP_BS1:b[o.bit]=A.sel(g,b[o.bit],one);break;
   case OP_BINV:b[o.bit]=A.add(b[o.bit],g);break;
   default:break;
  }
 }
};
struct Formula{Expr linear;vector<pair<Expr,Expr>> products;int cost=0;bool ok=false;};
static vector<u32> quant(const Expr&x){vector<u32> q;for(u32 a:x)if(a>0&&a<CBASE)q.push_back(a);return q;}
static int pcost(const Expr&a,const Expr&b){auto x=quant(a),y=quant(b);return !x.empty()&&!y.empty()&&x!=y;}
struct Candidate{u32 atom;Expr a,b;int cost;F residual;};
static map<u32,Formula> solveAll(const Snap&s,const vector<u32>&hosts,const unordered_map<u32,Pair>&prov,int only=-1){
 Elim base;vector<bool> excluded(900);
 for(u32 h:hosts)if(only<0||h==(u32)only)excluded[h]=true;
 base.insert(one,{0});
 // Preserve live classical measurement variables as additional exact
 // coordinates. Small affine forms are inserted first; larger forms
 // are optional and can never certify an inexact equality.
 for(int pass=1;pass<=4;pass++)for(u32 i=0;i<s.b.size();i++)if(s.b[i].size()==(size_t)pass)base.insert(s.b[i],{CBASE+i});
 size_t cr=base.rows.size();
 for(u32 q=0;q<900;q++)if(!excluded[q]&&!s.q[q].empty())base.insert(s.q[q],{q+1});
 vector<pair<u32,F>> target;set<u32> needed;
 for(u32 h:hosts)if(only<0||h==(u32)only){
  F f=s.q[h];Expr e;if(!base.reduce(f,e))continue;target.push_back({h,f});
  needed.insert(f.begin(),f.end());
 }
 vector<Candidate> terms;terms.reserve(8192);
 for(auto &[id,p]:prov){
  F residual{id};Expr e;if(!base.reduce(residual,e)||residual.empty())continue;
  bool relevant=true;for(u32 j:residual)if(!needed.count(j)){relevant=false;break;}
  if(!relevant)continue;
  Expr a,b;if(!base.solve(p.a,a)||!base.solve(p.b,b))continue;
  int cost=pcost(a,b);terms.push_back({id,move(a),move(b),cost,move(residual)});
 }
 sort(terms.begin(),terms.end(),[](auto&a,auto&b){return make_tuple(a.cost,a.a.size()+a.b.size(),a.residual.size(),a.atom)<make_tuple(b.cost,b.a.size()+b.b.size(),b.residual.size(),b.atom);});
 Elim quotient;
 for(u32 i=0;i<terms.size();i++)quotient.insert(terms[i].residual,{PBASE+i},64);
 map<u32,Formula> result;
 for(auto &[h,r]:target){
  Expr p;if(!quotient.solve(r,p))continue;
  F goal=s.q[h];Formula f;
  for(u32 j:p){
   assert(j>=PBASE&&j-PBASE<terms.size());auto&z=terms[j-PBASE];goal=xo(goal,F{z.atom});f.products.push_back({z.a,z.b});f.cost+=z.cost;
  }
  if(f.cost>32||!base.solve(goal,f.linear))continue;
  auto reconstruct=[&](const Expr&e){
   F v;
   for(u32 j:e){
    if(!j)v=xo(v,one);
    else if(j<CBASE){assert(j<=900&&!excluded[j-1]);v=xo(v,s.q[j-1]);}
    else {assert(j-CBASE<s.b.size());v=xo(v,s.b[j-CBASE]);}
   }return v;
  };
  F check=reconstruct(f.linear);
  for(u32 j:p){auto&z=terms[j-PBASE];auto&proof=prov.at(z.atom);assert(reconstruct(z.a)==proof.a&&reconstruct(z.b)==proof.b);check=xo(check,F{z.atom});}
  assert(check==s.q[h]);f.ok=true;result[h]=move(f);
 }
 cout<<"LOAN_SOLVE excluded "<<(only<0?hosts.size():1)<<" classical_rank "<<cr<<" joint_rank "<<base.rows.size()<<" quotient_targets "<<needed.size()<<" candidate_products "<<terms.size()<<" quotient_rank "<<quotient.rows.size()<<" solved "<<result.size()<<"\n"<<flush;
 return result;
}
static void writeExpr(ostream&out,const Expr&e){out<<e.size();for(u32 x:e)out<<" "<<x;out<<"\n";}
static void writeFormula(ostream&out,const Formula&f){out<<f.cost<<" "<<f.products.size()<<"\n";writeExpr(out,f.linear);for(auto&p:f.products){writeExpr(out,p.first);writeExpr(out,p.second);}}
int main(int ac,char**av){
 assert(ac==3);Kmb k;k.load(av[1]);assert(k.nq==900&&k.nops==132046043);
 LoanScan s(k);s.find_cells();
 u64 start=0,end=0;int depth=0;KDec d(k);KOp o;
 while(d.next(o)){
  u64 i=d.i-1;if(i<FIRST&&!depth)start=i;
  if(i>=LAST&&!depth){end=i;break;}
  if(o.base==OP_POP){if(o.hascond)depth++;else{assert(depth);depth--;}}
 }
 assert(start<FIRST&&end>=LAST);
 array<bool,900> used{};vector<bool> writes(k.nb);
 KDec scan(k);while(scan.next(o)){
  u64 i=scan.i-1;if(i<start)continue;if(i>=end)break;
  for(int j=0;j<o.nq;j++)used[o.q[j]]=true;
  if(o.base==OP_HMR||o.base==OP_BS0||o.base==OP_BS1||o.base==OP_BINV)writes[o.bit]=true;
 }
 vector<u32> hosts;for(u32 j=0;j<900;j++)if(!used[j])hosts.push_back(j);
 cout<<"LOAN_BOUNDARIES "<<start<<" "<<end<<" idle "<<hosts.size()<<"\n";
 u64 stable=0;for(auto&c:s.cells)stable+=!writes[c.g&0x7fffffff];
 cout<<"ROOT_MASK_STABLE "<<stable<<" of "<<s.cells.size()<<"\n";
 Snap a,z;KDec e(k);size_t ci=0;
 while(e.next(o)){
  u64 i=e.i-1;
  if(i==start){assert(s.guardids.empty());a={s.q,s.b};cout<<"LOAN_ENTRY provenance "<<s.prov.size()<<" overflow "<<s.A.overflow<<"\n"<<flush;}
  if(i==end){assert(s.guardids.empty());z={s.q,s.b};break;}
  if(ci<s.cells.size()&&i==s.cells[ci].l){
   auto&c=s.cells[ci++];assert(s.guardids.size()==1&&s.guardids[0]==c.g);
   s.b[c.coin]=s.A.sel(s.scope.back(),s.b[c.coin],s.A.fresh());
   while(e.i<c.r)assert(e.next(o));
  }else{
   bool h=false;for(int j=0;j<o.nq;j++)h|=!used[o.q[j]];
   s.step2(o,h);
  }
 }
 assert(ci==4026&&a.q.size()==900&&z.q.size()==900);
 auto x=solveAll(a,hosts,s.prov),y=solveAll(z,hosts,s.prov);
 ofstream out(av[2]);assert(out);out<<"BOUNDARY "<<start<<" "<<end<<"\n";
 u64 count=0;
 for(u32 h:hosts)if(x.count(h)&&y.count(h)){
  // All chosen hosts are excluded from both joint bases. Thus loans can
  // be applied simultaneously and restored in any order.
  cout<<"NONLINEAR_BANK "<<h<<" entry_paid "<<x[h].cost<<" exit_paid "<<y[h].cost<<" entry_products "<<x[h].products.size()<<" exit_products "<<y[h].products.size()<<"\n";
  out<<"HOST "<<h<<"\n";writeFormula(out,x[h]);writeFormula(out,y[h]);count++;
 }
 // If no mutually independent bank exists, try a single dirty-host loan
 // with other history coordinates still available. No additive claim.
 if(!count){
  for(u32 h:hosts){
   auto p=solveAll(a,hosts,s.prov,h);if(!p.count(h))continue;
   auto q=solveAll(z,hosts,s.prov,h);if(!q.count(h))continue;
   cout<<"SINGLE_NONLINEAR_BANK "<<h<<" entry_paid "<<p[h].cost<<" exit_paid "<<q[h].cost<<"\n";
   out<<"HOST "<<h<<"\n";writeFormula(out,p[h]);writeFormula(out,q[h]);count++;break;
  }
 }
 cout<<"LOAN_RESULT "<<count<<" provenance "<<s.prov.size()<<" full_prefix_overflow "<<s.A.overflow<<"\n"<<flush;
}
