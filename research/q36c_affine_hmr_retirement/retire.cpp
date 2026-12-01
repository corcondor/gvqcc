// SPDX-License-Identifier: Apache-2.0
// Exact phase-only HMR retirement: classical use audit + sparse GF(2) elimination.
// Original q36c donor authors and Apache-2.0 NOTICE retained.
#define main previous_rank_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <bitset>
struct Event{
 u64 i;u32 q,bit;bool bad=false,ok=false;u64 paid=0;
 vector<u64> uses;F v,debt;vector<KOp> erase;
};
struct Sc{int event;F g;};
bool phaseOp(int k){return k==OP_NEG||k==OP_Z||k==OP_CZ||k==OP_CCZ;}
bool bwrite(int k){return k==OP_HMR||k==OP_BS0||k==OP_BS1||k==OP_BINV;}
struct Retire{
 Kmb&k;Opt writer;Algebra A;
 vector<Event> ev;vector<int> last;
 map<u64,int> hmr,owner;vector<F>q,b;
 u64 count=0,paid=0,affine=0,checked=0,paidcand=0,eligible=0;
 Retire(Kmb&kk,size_t cap):k(kk),writer(kk,false,cap),A(cap),last(k.nb,-1),q(k.nq),b(k.nb){}
 void audit(){
  vector<int> stack;vector<bool> pub(k.nb);
  for(auto &[name,ids]:k.regs)if(!name.empty()&&name[0]=='E')for(u32 id:ids){assert((id&0x7fffffff)<pub.size());pub[id&0x7fffffff]=true;}
  KDec d(k);KOp o;
  auto cond=[&](u32 c){int z=last[c&0x7fffffff];if(z>=0&&(c>>31))ev[z].bad=true;return z;};
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;
   if(op==OP_POP){if(o.hascond)stack.push_back(cond(o.cond));else{assert(!stack.empty());stack.pop_back();}continue;}
   vector<int> refs;for(int x:stack)if(x>=0)refs.push_back(x);if(o.hascond){int x=cond(o.cond);if(x>=0)refs.push_back(x);}
   sort(refs.begin(),refs.end());refs.erase(unique(refs.begin(),refs.end()),refs.end());
   if(refs.size()==1&&phaseOp(op)){auto &e=ev[refs[0]];e.uses.push_back(i);if(op==OP_CCZ)e.paid++;}
   else for(int x:refs)ev[x].bad=true;
   if(bwrite(op)){
    int prev=last[o.bit];
    if(prev>=0&&(!stack.empty()||o.hascond||op==OP_BINV))ev[prev].bad=true;
    last[o.bit]=-1;
    if(op==OP_HMR&&stack.empty()&&!o.hascond&&!pub[o.bit]){
     last[o.bit]=ev.size();ev.push_back(Event{i,o.q[0],o.bit});
    }
   }
  }
  assert(stack.empty());
  for(int j=0;j<(int)ev.size();j++){auto &e=ev[j];if(e.bad)continue;
   eligible++;paidcand+=e.paid;hmr[e.i]=j;for(u64 i:e.uses){assert(!owner.count(i));owner[i]=j;}
  }
  cout<<"RETIRE_AUDIT candidates "<<ev.size()<<" eligible "<<eligible<<" paid_phase_candidates "<<paidcand<<"\n"<<flush;
 }
 F guard(u32 c){assert((c&0x7fffffff)<b.size());return c>>31?A.add(b[c&0x7fffffff],one):b[c&0x7fffffff];}
 // Sparse exact row elimination. The coefficient vector contains real
 // physical wire indices plus the constant-one column. Abandon expensive
 // rows conservatively rather than accepting any sampled equality.
 bool solve(Event&e){
  const F& v=q[e.q];KOp o=plain(OP_X,e.q);
  if(v.empty()){e.erase.clear();return true;}
  if(v==one){e.erase={o};return true;}
  map<F,u32> singles;F want=lin(v);bool c=v.front()==0;
  auto set=[&](vector<u32> ws,bool c0){
   e.erase.clear();if(c0)e.erase.push_back(o);for(u32 w:ws)e.erase.push_back(plain(OP_CX,w,e.q));return true;
  };
  for(u32 j=0;j<q.size();j++)if(j!=e.q&&!q[j].empty()&&q[j]!=one){
   F f=lin(q[j]);if(f==want)return set({j},c!=(q[j].front()==0));singles.try_emplace(move(f),j);
  }
  for(auto &[f,j]:singles){auto it=singles.find(xo(f,want));if(it!=singles.end()&&j!=it->second){
   u32 t=it->second;return set({j,t},c^(q[j].front()==0)^(q[t].front()==0));
  }}
  // Full affine span search for paid candidates, and small-support HMRs.
  if(!e.paid&&v.size()>4)return false;
  using Coef=bitset<901>;
  map<u32,pair<F,Coef>> rows;
  auto reduce=[&](F& f,Coef& coef){
   while(!f.empty()){
    auto p=rows.find(f.back());if(p==rows.end())break;
    f=xo(f,p->second.first);coef^=p->second.second;
    if(f.size()>4096||coef.count()>256)return false;
   }return true;
  };
  for(u32 j=0;j<=900;j++){
   if(j==e.q)continue;F f=j==900?one:q[j];if(f.empty())continue;Coef coef;coef.set(j);
   if(reduce(f,coef)&&!f.empty()){u32 pivot=f.back();rows.emplace(pivot,make_pair(move(f),coef));}
  }
  F f=v;Coef coef;if(!reduce(f,coef)||!f.empty()||coef.count()>96)return false;
  vector<u32> ws;for(u32 j=0;j<900;j++)if(coef[j])ws.push_back(j);
  // Reconstruct independently from the physical forms before accepting.
  F proof=coef[900]?one:zero;for(u32 j:ws)proof=xo(proof,q[j]);assert(proof==v);
  return set(move(ws),coef[900]);
 }
 void scan(){
  fill(last.begin(),last.end(),-1);
  for(auto &[name,ids]:k.regs)for(u32 id:ids){u32 j=id&0x7fffffff;
   if(!name.empty()&&name[0]=='S'){assert(j<q.size());q[j]=A.fresh();}
   else if(!name.empty()&&name[0]=='E'){assert(j<b.size());b[j]=A.fresh();}
  }
  vector<Sc> st;KDec d(k);KOp o;
  auto bitEvent=[&](u32 c){return last[c&0x7fffffff];};
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;u32 x=o.q[0],y=o.q[1],t=o.q[2];
   if(op==OP_POP){if(o.hascond)st.push_back({bitEvent(o.cond),guard(o.cond)});else{assert(!st.empty());st.pop_back();}continue;}
   F g=one;for(auto&s:st)g=A.prod(g,s.g);if(o.hascond)g=A.prod(g,guard(o.cond));
   auto hi=hmr.find(i);
   if(hi!=hmr.end()){
    auto &e=ev[hi->second];assert(op==OP_HMR&&st.empty()&&!o.hascond&&g==one);
    e.v=q[x];e.ok=solve(e);if(e.ok)affine++;
   }
   auto oi=owner.find(i);
   if(oi!=owner.end()){
    int id=oi->second;auto&e=ev[id];
    if(e.ok){
     F other=one;bool got=false;
     for(auto&s:st)if(s.event==id)got=true;else other=A.prod(other,s.g);
     if(o.hascond){if(bitEvent(o.cond)==id)got=true;else other=A.prod(other,guard(o.cond));}
     assert(got&&phaseOp(op));
     F p=one;for(int j=0;j<o.nq;j++)p=A.prod(p,q[o.q[j]]);
     e.debt=A.add(e.debt,A.prod(other,p));
    }
   }
   if(bwrite(op)){last[o.bit]=-1;if(hi!=hmr.end())last[o.bit]=hi->second;}
   if(g.empty())continue;
   switch(op){
    case OP_X:q[x]=A.add(q[x],g);break;
    case OP_CX:q[y]=A.add(q[y],A.prod(g,q[x]));break;
    case OP_CCX:q[t]=A.add(q[t],A.prod(g,A.prod(q[x],q[y])));break;
    case OP_SWAP:{F z=q[x];q[x]=A.sel(g,q[x],q[y]);q[y]=A.sel(g,q[y],z);break;}
    case OP_CSWAP:{F z=A.prod(A.prod(g,q[x]),A.add(q[y],q[t]));q[y]=A.add(q[y],z);q[t]=A.add(q[t],z);break;}
    case OP_HMR:q[x]=A.sel(g,q[x],zero);b[o.bit]=A.sel(g,b[o.bit],A.fresh());break;
    case OP_R:q[x]=A.sel(g,q[x],zero);break;
    case OP_BS0:b[o.bit]=A.sel(g,b[o.bit],zero);break;
    case OP_BS1:b[o.bit]=A.sel(g,b[o.bit],one);break;
    case OP_BINV:b[o.bit]=A.add(b[o.bit],g);break;
    case OP_NEG:case OP_Z:case OP_CZ:case OP_CCZ:break;
    default:abort();
   }
  }
  assert(st.empty());
  for(auto &e:ev)if(!e.bad&&e.ok){
   checked++;
   if(e.v!=e.debt)continue;
   // All uses of this independent coin are positive, diagonal only.
   // Replace the reset by its exact affine inverse, set the retired
   // private bit to zero and remove all coin-dependent phase operations.
   e.erase.push_back(bitgate(plain(OP_BS0),OP_BS0,e.bit));
   writer.patches[e.i]=e.erase;
   for(u64 i:e.uses){assert(!writer.patches.count(i));writer.patches[i]={};}
   count++;paid+=e.paid;
   cout<<"RETIRE "<<e.i<<" q "<<e.q<<" bit "<<e.bit<<" phase_ops "<<e.uses.size()<<" static_paid "<<e.paid<<" affine_ops "<<e.erase.size()-1<<"\n";
  }
  cout<<"RETIRE_SCAN eligible "<<eligible<<" affine "<<affine<<" checked "<<checked<<" HMR_removed "<<count<<" static_paid_saved "<<paid<<" overflow "<<A.overflow<<"\n"<<flush;
 }
 void save(const char*path,const char*mp){
  ofstream m(mp,ios::binary);assert(m);
  KDec d(k);KOp o;while(d.next(o)){u64 i=d.i-1;if(o.base==OP_HMR&&!writer.patches.count(i))m.write((char*)&i,8);}
  assert(m.good());m.close();writer.write(path);
 }
};
int main(int ac,char**av){
 assert(ac==5);Kmb k;k.load(av[1]);assert(k.nq==900);
 Retire r(k,stoul(av[4]));r.audit();r.scan();r.save(av[2],av[3]);
}
