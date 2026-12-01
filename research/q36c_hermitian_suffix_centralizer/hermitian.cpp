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

static u32 gf_mul(u32 a,u32 b){
 u32 z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&4096)a^=0x1053;}return z;
}
static u32 gf_trace(u32 a){u32 z=0;for(int i=0;i<12;i++){z^=a;a=gf_mul(a,a);}assert(z<2);return z;}
using Wd=array<u64,64>;
static Wd addw(Wd a,const Wd&b){for(int i=0;i<64;i++)a[i]^=b[i];return a;}
static u64 mix64(u64 z){z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
struct Capt{u64 at;array<F,12> form;array<Wd,12> samples;};
struct Rel{vector<u32> cells;};
static vector<Rel> dependencies(const vector<Wd>&v,int&rank){
 struct Row{Wd val,coef;};vector<Row> rows;rows.reserve(v.size());array<int,4096> pivot;pivot.fill(-1);
 vector<Rel> rels;
 for(size_t i=0;i<v.size();i++){
  Wd x=v[i],c{};c[i/64]|=1ULL<<(i%64);bool independent=false;
  for(int w=0;w<64&&!independent;w++)while(x[w]){
   int p=64*w+__builtin_ctzll(x[w]),r=pivot[p];
   if(r<0){pivot[p]=rows.size();rows.push_back({x,c});independent=true;break;}
   for(int j=w;j<64;j++)x[j]^=rows[r].val[j];
   for(int j=0;j<64;j++)c[j]^=rows[r].coef[j];
  }
  if(!independent){Rel r;for(size_t j=0;j<v.size();j++)if((c[j/64]>>(j%64))&1)r.cells.push_back(j);assert(!r.cells.empty());rels.push_back(move(r));}
 }
 rank=rows.size();return rels;
}
static F combine(const Capt&c,u32 m){
 F f=one;for(int j=0;j<12;j++)if((m>>j)&1)f=xo(f,c.form[j]);return f;
}
static Wd combine_sample(const Capt&c,u32 m){
 Wd x;x.fill(~0ULL);for(int j=0;j<12;j++)if((m>>j)&1)x=addw(x,c.samples[j]);return x;
}
static u32 perm(u32 m,int rev,int shift){u32 x=0;for(int j=0;j<12;j++)if((m>>j)&1)x|=1u<<((rev?(11-j+shift)%12:(j+shift)%12));return x;}
static void exact_relations(const vector<Capt>&cs,u32 ma,u32 mb,const vector<Rel>&rels,const char*path){
 vector<pair<F,F>> fg;set<u32> atoms{0};
 for(auto&c:cs){auto a=combine(c,ma),b=combine(c,mb);atoms.insert(a.begin(),a.end());atoms.insert(b.begin(),b.end());fg.push_back({move(a),move(b)});}
 cout<<"EXACT_ATOMS "<<atoms.size()<<"\n";if(atoms.size()>4096){cout<<"EXACT_RELATIONS not certified: atom budget\n";return;}
 vector<u32> ids(atoms.begin(),atoms.end());unordered_map<u32,u32> index;for(size_t i=0;i<ids.size();i++)index[ids[i]]=i;
 size_t N=ids.size(),W=(N+63)/64;
 vector<vector<u64>> gbit(cs.size(),vector<u64>(W));vector<vector<u32>> fids(cs.size());
 for(size_t t=0;t<cs.size();t++){for(u32 a:fg[t].first)fids[t].push_back(index.at(a));for(u32 b:fg[t].second){u32 j=index.at(b);gbit[t][j/64]^=1ULL<<(j%64);}}
 vector<Rel> sorted=rels;sort(sorted.begin(),sorted.end(),[](auto&a,auto&b){u32 la=a.cells.back()-a.cells.front(),lb=b.cells.back()-b.cells.front();return tie(la,a.cells)<tie(lb,b.cells);});
 ofstream out(path);u64 good=0,bad=0,small=~0ULL,smallspan=~0ULL;
 // All sampled candidates are checked against the exact square-free ANF.
 for(auto&rel:sorted){
  vector<u64> M(N*W);
  for(u32 t:rel.cells)for(u32 a:fids[t]){auto*p=&M[(size_t)a*W];auto&b=gbit[t];for(size_t j=0;j<W;j++)p[j]^=b[j];}
  auto bit=[&](u32 a,u32 b){return bool((M[(size_t)a*W+b/64]>>(b%64))&1);};
  bool ok=!bit(0,0);
  for(u32 a=1;a<N&&ok;a++){
   if(bit(a,a)^bit(a,0)^bit(0,a)){ok=false;break;}
   for(u32 b=1;b<a;b++)if(bit(a,b)!=bit(b,a)){ok=false;break;}
  }
  if(!ok){bad++;continue;}
  good++;u64 span=rel.cells.back()-rel.cells.front()+1;
  small=min<u64>(small,rel.cells.size());smallspan=min<u64>(smallspan,span);
  out<<ma<<" "<<mb<<" "<<rel.cells.size();for(u32 t:rel.cells)out<<" "<<t<<":"<<cs[t].at;out<<"\n";
  if(good<=8)cout<<"EXACT_RELATION support "<<rel.cells.size()<<" span "<<span<<" first "<<rel.cells.front()<<" last "<<rel.cells.back()<<"\n";
 }
 cout<<"EXACT_RELATIONS verified "<<good<<" rejected "<<bad<<" minimum_support "<<(good?small:0)<<" minimum_span "<<(good?smallspan:0)<<"\n";
}

// Prefer the newest left endpoint whenever two basis rows have the same
// pivot. When a dependent column reduces to zero, its support is a
// minimum-span relation in the streamed basis (sample screening only).
static vector<Rel> recent_dependencies(const vector<Wd>&v,int&rank){
 struct Row{Wd val,coef;u32 first;};vector<Row> rows;rows.reserve(v.size());array<int,4096> pivot;pivot.fill(-1);
 vector<Rel> rels;
 for(u32 i=0;i<v.size();i++){
  Row x{v[i],{},i};x.coef[i/64]|=1ULL<<(i%64);bool independent=false;
  for(int w=0;w<64&&!independent;w++)while(x.val[w]){
   int p=64*w+__builtin_ctzll(x.val[w]),r=pivot[p];
   if(r<0){pivot[p]=rows.size();rows.push_back(x);independent=true;break;}
   if(x.first>rows[r].first)swap(x,rows[r]);
   for(int j=w;j<64;j++)x.val[j]^=rows[r].val[j];
   for(int j=0;j<64;j++)x.coef[j]^=rows[r].coef[j];
   for(int j=0;j<64;j++)if(x.coef[j]){x.first=j*64+__builtin_ctzll(x.coef[j]);break;}
  }
  if(!independent){Rel r;for(u32 j=0;j<v.size();j++)if((x.coef[j/64]>>(j%64))&1)r.cells.push_back(j);assert(!r.cells.empty());rels.push_back(move(r));}
 }
 rank=rows.size();return rels;
}
using QForm=bitset<79>;
static vector<pair<int,int>> monomials(){
 vector<pair<int,int>> m{{-1,-1}};
 for(int i=0;i<12;i++)m.push_back({i,i});
 for(int i=0;i<12;i++)for(int j=i+1;j<12;j++)m.push_back({i,j});assert(m.size()==79);return m;
}
static QForm product_masks(u32 a,u32 b){
 auto m=monomials();QForm q;
 // (1+linear_a)(1+linear_b)
 q[0]=1;
 for(int i=0;i<12;i++)q[i+1]=((a>>i)&1)^((b>>i)&1)^(((a>>i)&1)&&((b>>i)&1));
 for(size_t z=13;z<m.size();z++){auto[i,j]=m[z];q[z]=(((a>>i)&1)&&((b>>j)&1))^(((a>>j)&1)&&((b>>i)&1));}
 return q;
}
static QForm chart_form(const vector<u32>&a){
 assert(a.size()%2==0);QForm q;
 for(size_t j=0;j<a.size();j+=2)q^=product_masks(a[j],a[j+1]);return q;
}
static vector<Wd> evaluate(const vector<Capt>&cs,const QForm&q){
 auto m=monomials();vector<Wd> out(cs.size());for(size_t t=0;t<cs.size();t++){
  if(q[0])out[t].fill(~0ULL);
  for(size_t j=1;j<m.size();j++)if(q[j]){auto[a,b]=m[j];for(int w=0;w<64;w++)out[t][w]^=cs[t].samples[a][w]&cs[t].samples[b][w];}
 }return out;
}
static int polar_rank(const QForm&q){
 auto m=monomials();array<u32,12> rows{};for(size_t j=13;j<m.size();j++)if(q[j]){auto[a,b]=m[j];rows[a]^=1u<<b;rows[b]^=1u<<a;}
 int r=0;for(int j=0;j<12;j++){int p=r;while(p<12&&!(rows[p]>>j&1))p++;if(p==12)continue;swap(rows[r],rows[p]);for(int t=0;t<12;t++)if(t!=r&&(rows[t]>>j&1))rows[t]^=rows[r];r++;}return r;
}
// Learn the quadratic form from contiguous 128-cell blocks rather than
// assuming that the q36c operand order matches the QV2 field chart.
// Every resulting candidate is independently verified in exact ANF.
static vector<QForm> learn_forms(const vector<Capt>&cs){
 auto m=monomials();vector<QForm> out;
 for(int offset=0;offset<4;offset++){
  array<QForm,79> rows{};
  for(size_t t=offset;t+128<=cs.size();t+=128){
   array<Wd,79> v{};
   for(size_t u=t;u<t+128;u++){
    for(size_t j=1;j<m.size();j++){auto[a,b]=m[j];for(int w=0;w<64;w++)v[j][w]^=cs[u].samples[a][w]&cs[u].samples[b][w];}
   }
   for(int w=0;w<8;w++)for(int bit=0;bit<64;bit++){
    QForm x;for(size_t j=1;j<m.size();j++)x[j]=(v[j][w]>>bit)&1;
    for(int j=78;j>=1;j--)if(x[j]){if(rows[j].any())x^=rows[j];else{rows[j]=x;break;}}
   }
  }
  vector<QForm> null;
  for(int j=1;j<79;j++)if(rows[j].none()){
   QForm x;x[j]=1;for(int k=j+1;k<79;k++)if(rows[k].any()&&((rows[k]&x).count()&1))x[k]=1;null.push_back(x);
  }
  cout<<"LEARN offset "<<offset<<" quadratic_kernel "<<null.size()<<"\n";
  size_t count=0;
  for(auto&x:null)if(polar_rank(x)>0){out.push_back(x);count++;}
  if(null.size()<=8){
   for(u32 mask=1;mask<(1u<<null.size());mask++){
    QForm x;for(size_t j=0;j<null.size();j++)if(mask>>j&1)x^=null[j];
    if(polar_rank(x)>=8)out.push_back(x);
   }
  }else{
   for(size_t i=0;i<min<size_t>(null.size(),24);i++)for(size_t j=i+1;j<min<size_t>(null.size(),24);j++){
    QForm x=null[i]^null[j];if(polar_rank(x)>=8)out.push_back(x);
   }
  }
 }
 return out;
}
static void exact_hermitian(const vector<Capt>&cs,const QForm&q,vector<Rel> rels,const char*path){
 auto m=monomials();set<u32> atoms{0};for(auto&c:cs)for(auto&f:c.form)atoms.insert(f.begin(),f.end());
 vector<u32> ids(atoms.begin(),atoms.end());unordered_map<u32,u32> index;for(size_t i=0;i<ids.size();i++)index[ids[i]]=i;
 size_t N=ids.size(),W=(N+63)/64;assert(N<=1024);
 // Precompute full exact ANF of each quadratic evaluation (diagonal stores
 // linear terms; the distinguished atom 0 is the constant one).
 size_t P=(N*(N+1)/2+63)/64;
 vector<vector<u64>> poly(cs.size(),vector<u64>(P));
 auto term=[](u32 a,u32 b){if(a>b)swap(a,b);if(a==0&&b)a=b;return size_t(b)*(b+1)/2+a;};
 for(size_t t=0;t<cs.size();t++){
  auto flip=[&](size_t p){poly[t][p/64]^=1ULL<<(p%64);};
  if(q[0])flip(0);
  for(size_t j=1;j<m.size();j++)if(q[j]){
   auto[a,b]=m[j];
   if(a==b){for(u32 x:cs[t].form[a])flip(term(index.at(x),index.at(x)));}
   else for(u32 x:cs[t].form[a])for(u32 y:cs[t].form[b])flip(term(index.at(x),index.at(y)));
  }
 }
 sort(rels.begin(),rels.end(),[](auto&a,auto&b){u32 la=a.cells.back()-a.cells.front(),lb=b.cells.back()-b.cells.front();return tie(la,a.cells)<tie(lb,b.cells);});
 ofstream out(path);out<<"ANF "<<q.to_string()<<"\n";
 vector<Rel> exact;u64 bad=0;
 for(auto&r:rels){
  vector<u64> v(P);for(u32 t:r.cells)for(size_t j=0;j<P;j++)v[j]^=poly[t][j];
  bool ok=true;for(u64 x:v)ok&=x==0;if(!ok){bad++;continue;}exact.push_back(r);
  out<<r.cells.size();for(u32 t:r.cells)out<<" "<<t;out<<"\n";
 }
 // Interval packing: earliest finishing relations first; strict no-overlap
 // on each bank and no shared pivot, to expose the cost of storage.
 cout<<"HERM_EXACT atoms "<<N<<" verified "<<exact.size()<<" rejected "<<bad<<" min_span "<<(exact.empty()?0:exact.front().cells.back()-exact.front().cells.front()+1)<<"\n";
 if(exact.empty())return;
 sort(exact.begin(),exact.end(),[](auto&a,auto&b){return tie(a.cells.back(),a.cells.front())<tie(b.cells.back(),b.cells.front());});
 for(int banks:{1,2,4,8,14}){
  vector<int> end(banks,-1);set<u32> piv;int count=0;
  for(auto&r:exact){u32 lo=r.cells.front(),hi=r.cells.back();if(piv.count(hi))continue;int best=-1;
   for(int j=0;j<banks;j++)if(end[j]<(int)lo&&(best<0||end[j]>end[best]))best=j;
   if(best<0)continue;end[best]=hi;piv.insert(hi);count++;
  }
  cout<<"HERM_SCHEDULE banks "<<banks<<" selected "<<count<<"\n";
 }
}
int main(int ac,char**av){
 assert(ac==3);Kmb k;k.load(av[1]);assert(k.nq==900&&k.nops==132046043);
 Scan s(k,2048);s.find_cells();
 // Local coordinate chart is deliberately overcomplete: every unknown
 // data/history wire and classical value at the seam is independently
 // variable. Thus an ANF identity is not dependent on sampled DQI states.
 for(u32 j=0;j<900;j++)s.q[j]=scratch0.count(j)?zero:s.A.fresh();
 for(u32 j=0;j<k.nb;j++)s.b[j]=s.A.fresh();
 KDec d(k);KOp o;size_t ci=0;vector<Capt> cs;cs.reserve(s.cells.size());
 while(d.next(o)){
  u64 i=d.i-1;
  if(i<FIRST){if(o.base==OP_POP)s.step(o);continue;}
  if(i>=LAST)break;
  if(ci<s.cells.size()&&i==s.cells[ci].l){
   Cell&c=s.cells[ci++];set<u32> neg;
   for(auto[w,p]:c.lits)if(!p)neg.insert(w);
   assert(neg.size()==12);
   vector<u32> ordered;
   for(auto&g:c.body)if(g.base==OP_CCX||g.base==OP_CCZ)for(int j=0;j<g.nq;j++)if(neg.count(g.q[j])&&find(ordered.begin(),ordered.end(),g.q[j])==ordered.end())ordered.push_back(g.q[j]);
   assert(ordered.size()==12);
   Capt x{};x.at=c.l;
   for(int j=0;j<12;j++)x.form[j]=s.q[ordered[j]];
   cs.push_back(move(x));
   s.b[c.coin]=s.A.sel(s.scope.back(),s.b[c.coin],s.A.fresh());
   while(d.i<c.r){assert(d.next(o));}
  }else s.step(o);
 }
 assert(cs.size()==4026);
 unordered_map<u32,Wd> cache;Wd ones;ones.fill(~0ULL);cache.emplace(0,ones);
 for(auto&c:cs)for(int j=0;j<12;j++)for(u32 a:c.form[j]){
  auto it=cache.find(a);if(it==cache.end()){Wd x;for(int w=0;w<64;w++)x[w]=mix64(u64(a)*0xd1b54a32d192ed03ULL+u64(w)*0x9e3779b97f4a7c15ULL+0x12575ULL);it=cache.emplace(a,x).first;}
  c.samples[j]=addw(c.samples[j],it->second);
 }
 cout<<"LOCAL_CHART cells "<<cs.size()<<" atoms "<<cache.size()<<" overflow "<<s.A.overflow<<"\n";

 vector<QForm> qs;vector<u32> known={844,440,2622,1336,2626,1048,3584,696,1568,2048};
 for(int sh=0;sh<12;sh++)for(int rev=0;rev<2;rev++){
  vector<u32> c;for(u32 a:known)c.push_back(perm(a,rev,sh));qs.push_back(chart_form(c));
 }
 auto more=learn_forms(cs);qs.insert(qs.end(),more.begin(),more.end());set<string> seen;
 QForm best;vector<Rel> bestrels;int br=4026,pr=0;
 for(auto&q:qs){
  if(!seen.insert(q.to_string()).second)continue;
  int p=polar_rank(q);if(p<2)continue;
  int rank=0;auto rel=recent_dependencies(evaluate(cs,q),rank);
  cout<<"HERM_TRIAL polar_rank "<<p<<" rank "<<rank<<" relations "<<rel.size()<<" anf "<<q.to_string()<<"\n"<<flush;
  if(rank<br||(rank==br&&p>pr)){br=rank;pr=p;best=q;bestrels=move(rel);}
  if(br<=631&&pr>=10)break;
 }
 if(!bestrels.empty())exact_hermitian(cs,best,move(bestrels),av[2]);
 else cout<<"HERM_EXACT verified 0\n";
}
