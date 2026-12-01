// SPDX-License-Identifier: Apache-2.0
// Affine observer/measurement pullback for the exact q36c root scan.
// Search a direction in the 50-dimensional untouched subspace. All
// intervening nonlinear and measurement observers constrain that direction.
// Selected diagonal affine observers may be evaluated before the scan.
#define main old_cell_main
#include "../q36c_temporal_trace_centralizer/cell.cpp"
#undef main
using namespace std;
struct LinSys{
 array<u64,64> row{};array<bool,64> rhs{};bool valid=true;
 bool add(u64 x,bool b=false){
  while(x){int p=63-__builtin_clzll(x);if(row[p]){x^=row[p];b^=rhs[p];}else{row[p]=x;rhs[p]=b;return true;}}
  if(b)valid=false;return valid;
 }
 u64 solution()const{
  assert(valid);u64 z=0;for(int p=0;p<64;p++)if(row[p]&&(rhs[p]^(__builtin_parityll(row[p]&z)!=0)))z|=1ULL<<p;return z;
 }
 size_t rank()const{size_t n=0;for(auto x:row)n+=x!=0;return n;}
};
static bool simple(const F&f){return f.empty()||f.back()<=900;}
static F pull(const F&f,const vector<F>&chart){
 F r;for(u32 a:f){if(a==0)r=xo(r,one);else {assert(a<=900);r=xo(r,chart[a-1]);}}
 return r;
}
static KOp guardop(KOp x,const KOp&old){return old.hascond?withcond(x,old.cond):x;}
static bool in(const F&f,u32 j){return binary_search(f.begin(),f.end(),j);}
struct Observer{u64 at;KOp op;vector<F> forms;vector<u64> cov;};
static vector<KOp> phase_emit(const Observer&x){
 struct R{bitset<900>a;bool rhs;};
 map<u32,R> rows;
 for(auto&f:x.forms){
  assert(simple(f));R r{};r.rhs=!in(f,0);for(auto j:f)if(j)r.a.set(j-1);
  for(auto&[p,s]:rows)if(r.a[p]){r.a^=s.a;r.rhs^=s.rhs;}
  if(r.a.none()){if(r.rhs)return {};continue;}
  u32 p=0;while(!r.a[p])p++;
  for(auto&[j,s]:rows)if(s.a[p]){s.a^=r.a;s.rhs^=r.rhs;}
  rows.emplace(p,r);
 }
 vector<KOp> out,changes;vector<u32> piv;
 auto add=[&](KOp o){out.push_back(guardop(o,x.op));};
 for(auto&[p,r]:rows){piv.push_back(p);for(u32 j=0;j<900;j++)if(j!=p&&r.a[j]){assert(!rows.count(j));changes.push_back(plain(OP_CX,j,p));}if(!r.rhs)changes.push_back(plain(OP_X,p));}
 for(auto&g:changes)add(g);
 if(piv.empty())add(plain(OP_NEG));else if(piv.size()==1)add(plain(OP_Z,piv[0]));else if(piv.size()==2)add(plain(OP_CZ,piv[0],piv[1]));else throw runtime_error("unexpected phase degree");
 for(auto i=changes.rbegin();i!=changes.rend();i++)add(*i);
 return out;
}
static void init_symbolic(Scan&s){
 s.A.next=901; // reserve exactly 1..900 as independent input coordinate atoms
 for(u32 j=0;j<900;j++)s.q[j]=F{j+1};
 for(u32 j=0;j<s.k.nb;j++)s.b[j]=s.A.fresh();
}
static bool bwrite(int o){return o==OP_HMR||o==OP_BS0||o==OP_BS1||o==OP_BINV;}
int main(int ac,char**av){
 assert(ac==4);Kmb k;k.load(av[1]);assert(k.nq==900&&k.nops==132046043);
 Scan scan(k,2048);scan.find_cells();init_symbolic(scan);
 u64 start=0,end=0;
 int depth=0;KDec d(k);KOp o;
 while(d.next(o)){
  u64 i=d.i-1;
  if(i<FIRST&&depth==0)start=i;
  if(i>=LAST&&depth==0){end=i;break;}
  if(o.base==OP_POP){if(o.hascond)depth++;else{assert(depth);depth--;}}
 }
 assert(start<FIRST&&end>=LAST&&end-start<10000000);
 cout<<"PULLBACK_BOUNDARY "<<start<<" "<<end<<"\n";
 array<bool,900> used{};vector<bool> changed(k.nb);


 KDec e(k);size_t ci=0;
 while(e.next(o)){
  u64 i=e.i-1;if(i<start)continue;if(i==end)break;
  if(ci<scan.cells.size()&&i==scan.cells[ci].l){
   Cell&c=scan.cells[ci++];assert(scan.guardids.size()==1&&scan.guardids[0]==c.g);
   for(auto&op:c.body){for(int j=0;j<op.nq;j++)used[op.q[j]]=true;if(bwrite(op.base))changed[op.bit]=true;}
   scan.b[c.coin]=scan.A.sel(scan.scope.back(),scan.b[c.coin],scan.A.fresh());
   while(e.i<c.r)assert(e.next(o));
  }else{
   for(int j=0;j<o.nq;j++)used[o.q[j]]=true;if(bwrite(o.base))changed[o.bit]=true;scan.step(o);
  }
 }
 assert(ci==4026&&scan.guardids.empty());
 vector<F> endchart=scan.q;vector<u32> idle;
 for(u32 j=0;j<900;j++)if(!used[j]){idle.push_back(j);assert(endchart[j]==F{j+1});}
 assert(idle.size()<=63);
 cout<<"PULLBACK_IDLE "<<idle.size()<<" local_atoms "<<scan.A.next<<" overflow "<<scan.A.overflow<<"\n";
 Scan suffix(k,2048);init_symbolic(suffix);
 array<u64,900> cov{};for(size_t j=0;j<idle.size();j++)cov[idle[j]]=1ULL<<j;
 vector<Observer> observers;LinSys constraints;
 u64 tried=0,affine=0,directions=0,chosen=~0ULL,delta=0;u32 pivot=900;
 KOp chosenop{};F ellend,ellstart;vector<KOp> moved;
 KDec f(k);while(f.next(o)){
  u64 i=f.i-1;if(i<end)continue;
  int op=o.base;u32 a=o.q[0],b=o.q[1],t=o.q[2];bool unconditional=suffix.guardids.empty()&&!o.hascond;
  if((op==OP_HMR||op==OP_R)&&unconditional&&cov[a]&&constraints.rank()<idle.size()){
   tried++;LinSys sys=constraints;
   for(u32 j=0;j<900&&sys.valid;j++)if(j!=a)sys.add(cov[j],false);
   sys.add(cov[a],true);
   if(sys.valid){
    directions++;
    u64 v=sys.solution();assert(__builtin_parityll(v&cov[a]));
    for(u32 j=0;j<900;j++)if(j!=a)assert(!__builtin_parityll(v&cov[j]));
    F ep=suffix.q[a];
    if(simple(ep)){
     F sp=pull(ep,endchart);
     if(simple(sp)){
      affine++;
      for(size_t j=0;j<idle.size();j++)if((v>>j&1)&&in(ep,idle[j]+1)&&in(sp,idle[j]+1)){pivot=idle[j];break;}
      if(pivot<900){
       for(u32 q:idle)assert(in(ep,q+1)==in(sp,q+1));
       bool parity=false;for(size_t j=0;j<idle.size();j++)if((v>>j&1)&&in(ep,idle[j]+1))parity=!parity;assert(parity);
       chosen=i;chosenop=o;delta=v;ellend=move(ep);ellstart=move(sp);
       break;
      }
     }
    }
   }
  }
  if(op==OP_Z||op==OP_CZ){
   bool relevant=false;for(int j=0;j<o.nq;j++)relevant|=cov[o.q[j]]!=0;
   if(relevant){
    bool ok=suffix.guardids.empty()&&(!o.hascond||!changed[o.cond&0x7fffffffu]);
    Observer obs{i,o,{},{}};
    for(int j=0;j<o.nq&&ok;j++){
     F z=suffix.q[o.q[j]];if(!simple(z)){ok=false;break;}
     F y=pull(z,endchart);if(!simple(y)){ok=false;break;}
     obs.forms.push_back(move(y));obs.cov.push_back(cov[o.q[j]]);
    }
    if(ok)observers.push_back(move(obs));else for(int j=0;j<o.nq;j++)constraints.add(cov[o.q[j]]);
   }
  }else if(op==OP_CCZ){for(int j=0;j<o.nq;j++)constraints.add(cov[o.q[j]]);}
  else if(op==OP_CX){if(unconditional)cov[b]^=cov[a];else constraints.add(cov[a]);}
  else if(op==OP_SWAP){if(unconditional)swap(cov[a],cov[b]);else constraints.add(cov[a]^cov[b]);}
  else if(op==OP_CCX){constraints.add(cov[a]);constraints.add(cov[b]);}
  else if(op==OP_CSWAP){constraints.add(cov[a]);constraints.add(cov[b]);constraints.add(cov[t]);}
  else if(op==OP_R||op==OP_HMR){constraints.add(cov[a]);if(unconditional)cov[a]=0;}
  if(bwrite(op))changed[o.bit]=true;
  suffix.step(o);
  if(constraints.rank()==idle.size()){cout<<"PULLBACK_EXHAUSTED at "<<i<<"\n";break;}
 }
 cout<<"PULLBACK_SEARCH measurements "<<tried<<" directions "<<directions<<" affine "<<affine<<" optional_observers "<<observers.size()<<" constraint_rank "<<constraints.rank()<<"\n";
 Opt writer(k,false,64);vector<KOp> pre,post;u64 moved_count=0;
 if(chosen!=~0ULL){
  for(auto&x:observers){
   bool need=false;for(u64 c:x.cov)need|=__builtin_parityll(c&delta)!=0;
   if(need){auto gates=phase_emit(x);pre.insert(pre.end(),gates.begin(),gates.end());writer.patches[x.at]={};moved_count++;}
  }
  // T_start d=e_pivot, and T_end^{-1} decodes the same covector after
  // the root window. Reset the pivot in the encoded coordinates only.
  vector<KOp> first,second;
  for(size_t j=0;j<idle.size();j++)if(idle[j]!=pivot&&(delta>>j&1))first.push_back(plain(OP_CX,pivot,idle[j]));
  auto rhs=[&](const F&z){
   vector<KOp> v;assert(in(z,pivot+1));
   for(u32 a:z)if(a==0)v.push_back(plain(OP_X,pivot));else if(a!=pivot+1)v.push_back(plain(OP_CX,a-1,pivot));
   return v;
  };
  auto a=rhs(ellstart),b=rhs(ellend);
  pre.insert(pre.end(),first.begin(),first.end());pre.insert(pre.end(),a.begin(),a.end());
  if(chosenop.base==OP_HMR){
   u32 fresh=k.nb+writer.scratch++;KOp m=plain(OP_HMR,pivot);m.hasbit=true;m.bit=fresh;pre.push_back(m);
   writer.patches[chosen]={bitgate(plain(OP_BS0),OP_BS0,chosenop.bit),withcond(bitgate(plain(OP_BINV),OP_BINV,chosenop.bit),fresh)};
  }else{pre.push_back(plain(OP_R,pivot));writer.patches[chosen]={};}
  // Undo encoded coordinates only AFTER the scan; pivot remains available
  // as a clean bank throughout the scan. Actual x' = x xor delta*v.
  post.insert(post.end(),b.rbegin(),b.rend());post.insert(post.end(),first.rbegin(),first.rend());
  KDec g(k);while(g.next(o)){u64 i=g.i-1;if(i==start){pre.push_back(o);writer.patches[i]=pre;}if(i==end){post.push_back(o);writer.patches[i]=post;break;}}
  cout<<"PULLBACK_RELEASED 1 host "<<pivot<<" old_measurement "<<chosen<<" old_kind "<<int(chosenop.base)<<" direction_weight "<<__builtin_popcountll(delta)<<" entry_parity "<<ellstart.size()<<" exit_parity "<<ellend.size()<<" moved_phase "<<moved_count<<" added_paid 0\n";
 }else cout<<"PULLBACK_RELEASED 0\n";
 ofstream mp(av[3],ios::binary);KDec g(k);while(g.next(o)){
  u64 i=g.i-1;
  if(i==start&&chosen!=~0ULL&&chosenop.base==OP_HMR)mp.write((char*)&chosen,8);
  if(o.base==OP_HMR&&(i!=chosen))mp.write((char*)&i,8);
 }
 mp.close();writer.write(av[2]);
}
