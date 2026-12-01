// SPDX-License-Identifier: Apache-2.0
// Transfer coherent-product retention to the exact 900Q q36c donor.
// Original KMB: Syed Asad Ali, Atakan Aldemir, Team ThemBones, Tony Li, Konrad.
#define main previous_rank_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <optional>
struct Site{
 u64 i;KOp op;u32 a,b,t;F x,y,g,old;size_t depth;u64 cv;
};
struct Affine{bool ok=false,c=false;vector<u32>w;};
struct Cache{
 Kmb&k;Opt writer;Algebra A;u64 window,floor=0;
 vector<F>q,b,scope{one};vector<u64>touch,wr,bwr;
 map<vector<F>,deque<Site>> history;
 u64 probes=0,groups=0,direct=0,host=0,phase=0,splitcount=0,uncond=0,ccx=0,ccz=0,hmr=0;
 Cache(Kmb&kk,size_t cap,u64 w):k(kk),writer(kk,false,cap),A(cap),window(w),
 q(k.nq),b(k.nb),touch(k.nq),wr(k.nq),bwr(k.nb){
  for(auto &[name,ids]:k.regs)for(u32 id:ids){u32 j=id&0x7fffffff;
   if(!name.empty()&&name[0]=='S'){assert(j<q.size());q[j]=A.fresh();}
   else if(!name.empty()&&name[0]=='E'){assert(j<b.size());b[j]=A.fresh();}
  }
 }
 F guard(u32 id){assert((id&0x7fffffff)<b.size());return id>>31?A.add(b[id&0x7fffffff],one):b[id&0x7fffffff];}
 // Represent a Boolean affine function using current physical wires.
 // Full sorted-vector equality, never hash or sample equality.
 Affine represent(const F&f,u32 forbid1,u32 forbid2){
  if(f.empty()||f==one)return {true,f==one,{}};
  map<F,u32> d;F want=lin(f);bool fc=f.front()==0;
  for(u32 j=0;j<q.size();j++)if(j!=forbid1&&j!=forbid2&&!q[j].empty()&&q[j]!=one){
   F l=lin(q[j]);if(l==want)return {true,fc!=(q[j].front()==0),{j}};
   d.try_emplace(move(l),j);
  }
  for(auto &[l,i]:d){auto it=d.find(xo(l,want));if(it!=d.end()&&it->second!=i){
   u32 j=it->second;bool c=fc^(q[i].front()==0)^(q[j].front()==0);return {true,c,{i,j}};
  }}
  return {};
 }
 int quotient(const Site&a,const Site&z){
  vector<F> v{z.x,z.y};int u=chart(a.x,v),w=chart(a.y,v);
  if(u<0||w<0)return -1;
  vector<int> d(4);for(int s=0;s<4;s++)d[s]=(ev(u,s,2)&&ev(w,s,2))^(s==3);
  return poly(d,2,1);
 }
 // Merge identical wire terms in GF(2) before emitting gates.
 Affine combine(Affine r,int p,u32 a,u32 b,u32 extra=0xffffffff){
  assert(r.ok&&p>=0&&p<8);r.c^=bool(p&1);if(p&2)r.w.push_back(a);if(p&4)r.w.push_back(b);
  if(extra!=0xffffffff)r.w.push_back(extra);
  sort(r.w.begin(),r.w.end());vector<u32> w;
  for(size_t i=0,j;i<r.w.size();i=j){for(j=i+1;j<r.w.size()&&r.w[j]==r.w[i];j++);if((j-i)&1)w.push_back(r.w[i]);}
  r.w=move(w);return r;
 }
 vector<KOp> emit(const Site&z,const Affine&r,u32 target,bool ph){
  vector<KOp> v;if(r.c)v.push_back(gate(z.op,ph?OP_Z:OP_X,target));
  for(u32 j:r.w){
   if(ph)v.push_back(j==target?gate(z.op,OP_Z,target):gate(z.op,OP_CZ,j,target));
   else {assert(j!=target);v.push_back(gate(z.op,OP_CX,j,target));}
  }
  return v;
 }
 bool splitAllowed(const Site&a,const Site&z){
  if(a.depth||!a.op.hascond||a.g.empty()||a.g==one||a.g==z.g)return false;
  return bwr[a.op.cond&0x7fffffff]==a.cv;
 }
 // Use an existing possibly dirty target as cache. No earlier gate changes.
 bool directReuse(const Site&a,const Site&z,int p){
  if(a.op.base!=OP_CCX||a.t==z.t&&z.op.base==OP_CCX||wr[a.t]!=a.i+1)return false;
  bool split=a.g!=one&&a.g!=z.g;
  if(split&&!splitAllowed(a,z))return false;
  bool ph=z.op.base==OP_CCZ;
  auto v=represent(a.old,a.t,ph?0xffffffff:z.t);if(!v.ok)return false;
  v=combine(move(v),p,z.a,z.b,a.t);
  auto r=emit(z,v,z.t,ph);
  if(split){
   vector<KOp>w{withcond(plain(OP_POP),a.op.cond)};
   w.insert(w.end(),r.begin(),r.end());w.push_back(plain(OP_POP));
   w.push_back(withcond(plain(OP_POP),a.op.cond^0x80000000u));w.push_back(z.op);w.push_back(plain(OP_POP));r=move(w);
   splitcount++;
  }else if(z.depth==0&&!z.op.hascond)uncond++;
  assert(!writer.patches.count(z.i));writer.patches[z.i]=move(r);
  direct++;if(ph)phase++;
  cout<<"CACHE_DIRECT "<<a.i<<" "<<z.i<<" phase "<<ph<<" split "<<split<<" source "<<a.t<<" lower "<<p<<"\n";
  return true;
 }
 // Carry one product in a proven-zero untouched existing wire; retire it
 // from the terminal target and that target's exact pre-update affine value.
 bool parkedReuse(const Site&a,const Site&z,int p){
  if(z.op.base!=OP_CCX||a.g!=z.g)return false;
  for(u32 h=0;h<q.size();h++){
   if(h==a.a||h==a.b||h==a.t||h==z.a||h==z.b||h==z.t||!q[h].empty()||touch[h]>a.i)continue;
   auto t0=represent(z.old,z.t,h);if(!t0.ok)continue;
   vector<KOp> first{gate(a.op,OP_CCX,a.a,a.b,h),gate(a.op,a.op.base==OP_CCX?OP_CX:OP_CZ,h,a.t)};
   // t' = t0 xor h xor ell. Clear h with t', t0 and ell.
   Affine u{true,false,{h}};auto add=emit(z,combine(move(u),p,z.a,z.b),z.t,false);
   auto clear=emit(z,combine(move(t0),p,z.a,z.b,z.t),h,false);
   add.insert(add.end(),clear.begin(),clear.end());
   assert(!writer.patches.count(a.i)&&!writer.patches.count(z.i));
   writer.patches[a.i]=move(first);writer.patches[z.i]=move(add);
   host++;if(a.op.base==OP_CCZ)phase++;
   if(z.depth==0&&!z.op.hascond)uncond++;
   cout<<"CACHE_PARK "<<a.i<<" "<<z.i<<" first "<<int(a.op.base)<<" host "<<h<<" lower "<<p<<"\n";return true;
  }return false;
 }
 bool query(const Site&z){
  auto key=basis({z.x,z.y});if(key.size()!=2)return false;
  auto &old=history[key];
  while(!old.empty()&&(old.front().i<floor||z.i-old.front().i>window))old.pop_front();
  if(!old.empty())groups++;
  // Prioritize reuse without modifying any earlier gate.
  for(auto a=old.rbegin();a!=old.rend();++a){if(a->i>=z.i)continue;probes++;int p=quotient(*a,z);if(p>=0&&directReuse(*a,z,p))return true;}
  for(auto a=old.rbegin();a!=old.rend();++a){if(a->i>=z.i)continue;probes++;int p=quotient(*a,z);if(p>=0&&parkedReuse(*a,z,p))return true;}
  return false;
 }
 void remember(const Site&z){
  auto key=basis({z.x,z.y});if(key.size()!=2)return;
  auto &old=history[key];old.push_back(z);if(old.size()>32)old.pop_front();
 }
 void scan(){
  KDec d(k);KOp o;
  while(d.next(o)){
   u64 i=d.i-1;int op=o.base;u32 x=o.q[0],y=o.q[1],t=o.q[2];
   if(op==OP_POP){if(o.hascond)scope.push_back(A.prod(scope.back(),guard(o.cond)));else{assert(scope.size()>1);scope.pop_back();}continue;}
   F g=scope.back();if(o.hascond)g=A.prod(g,guard(o.cond));
   bool isccx=op==OP_CCX,isccz=op==OP_CCZ;
   ccx+=isccx;ccz+=isccz;hmr+=op==OP_HMR;
   if(!g.empty()&&(isccx||isccz)){
    assert(x!=y&&x!=t&&y!=t);
    u32 w[3]={x,y,t};vector<Site> sites;
    int n=isccx?1:3;
    for(int j=0;j<n;j++){
     u32 a=w[j],b0=w[(j+1)%3],z=w[(j+2)%3];
     sites.push_back({i,o,a,b0,z,q[a],q[b0],g,isccx?q[z]:zero,scope.size()-1,o.hascond?bwr[o.cond&0x7fffffff]:0});
    }
    bool hit=false;for(auto&s:sites)if(query(s)){hit=true;break;}
    // Nonoverlapping intervals are a conservative compositional certificate.
    if(hit){floor=i+1;history.clear();}
    else for(auto&s:sites)remember(s);
   }
   for(int j=0;j<o.nq;j++)touch[o.q[j]]=i+1;
   // Count even guarded writes as barriers, including provably dead ones.
   switch(op){
    case OP_X:case OP_R:case OP_HMR:wr[x]=i+1;break;
    case OP_CX:wr[y]=i+1;break;
    case OP_CCX:wr[t]=i+1;break;
    case OP_SWAP:wr[x]=wr[y]=i+1;break;
    case OP_CSWAP:wr[y]=wr[t]=i+1;break;
    default:break;
   }
   if(o.hasbit)bwr[o.bit]=i+1;
   if(g.empty())continue;
   switch(op){
    case OP_X:q[x]=A.add(q[x],g);break;
    case OP_CX:q[y]=A.add(q[y],A.prod(g,q[x]));break;
    case OP_CCX:q[t]=A.add(q[t],A.prod(g,A.prod(q[x],q[y])));break;
    case OP_SWAP:{F s=q[x];q[x]=A.sel(g,q[x],q[y]);q[y]=A.sel(g,q[y],s);break;}
    case OP_CSWAP:{F s=A.prod(A.prod(g,q[x]),A.add(q[y],q[t]));q[y]=A.add(q[y],s);q[t]=A.add(q[t],s);break;}
    case OP_R:q[x]=A.sel(g,q[x],zero);break;
    case OP_HMR:q[x]=A.sel(g,q[x],zero);b[o.bit]=A.sel(g,b[o.bit],A.fresh());break;
    case OP_BS0:b[o.bit]=A.sel(g,b[o.bit],zero);break;
    case OP_BS1:b[o.bit]=A.sel(g,b[o.bit],one);break;
    case OP_BINV:b[o.bit]=A.add(b[o.bit],g);break;
    case OP_NEG:case OP_Z:case OP_CZ:case OP_CCZ:break;
    default:abort();
   }
  }
  assert(scope.size()==1);
  cout<<"CACHE_SCAN ops "<<k.nops<<" CCX "<<ccx<<" CCZ "<<ccz<<" HMR "<<hmr<<" groups "<<groups<<" probes "<<probes<<" direct "<<direct<<" parked "<<host<<" phase "<<phase<<" guarded_split "<<splitcount<<" static_saved "<<direct+host-splitcount<<" unconditional_saved "<<uncond<<" overflow "<<A.overflow<<"\n"<<flush;
 }
};
int main(int ac,char**av){
 assert(ac==5);Kmb k;k.load(av[1]);assert(k.nq==900);
 Cache c(k,stoul(av[3]),stoull(av[4]));c.scan();c.writer.write(av[2]);
}
