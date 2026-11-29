#pragma once
#include "abstract.hpp"
#include "product_atoms.hpp"
struct Form {
 static constexpr unsigned cap=8;
 array<U,cap> a{}; uint8_t n=0, c=0;
 bool operator==(Form const&o)const{return n==o.n&&c==o.c&&equal(a.begin(),a.begin()+n,o.a.begin());}
 bool sameSupport(Form const&o)const{return n==o.n&&equal(a.begin(),a.begin()+n,o.a.begin());}
};
struct Affine {
 struct Undo {U id,stamp; Form old;};
 struct Frame {size_t start;uint8_t mode;};
 vector<Form> q;vector<U> marks;vector<Undo> log;vector<Frame> f;U atoms=0; optional<Gate> tail; bool pairs=true; L pair_ccx=0,pair_ccz=0; ProductAtoms products; L reused_ccx=0,reused_ccz=0;
 Affine(U Q):q(Q),marks(Q){f.push_back({0,1});}
 Form fresh(){Form x;x.n=1;x.a[0]=++atoms;assert(atoms);return x;}
 Form sum(Form const&a,Form const&b){Form z;z.c=a.c^b.c;unsigned i=0,j=0;while(i<a.n||j<b.n){if(i<a.n&&j<b.n&&a.a[i]==b.a[j]){++i;++j;continue;}if(z.n==Form::cap)return fresh();z.a[z.n++]=(j==b.n||(i<a.n&&a.a[i]<b.a[j]))?a.a[i++]:b.a[j++];}return z;}
 void set(U id,Form x){if(q[id]==x)return;U d=f.size()-1;if(d&&marks[id]!=d){log.push_back({id,marks[id],q[id]});marks[id]=d;}q[id]=x;}
 void assign(U id,Form x,uint8_t c){if(c==0||q[id]==x)return;set(id,c==1?x:fresh());}
 void enter(uint8_t m){f.push_back({log.size(),m});}
 void exit(){auto frame=f.back();vector<pair<U,Form>> z;while(log.size()>frame.start){auto a=log.back();log.pop_back();Form cur=q[a.id];q[a.id]=a.old;marks[a.id]=a.stamp;if(!(cur==a.old)&&frame.mode)z.push_back({a.id,frame.mode==1?cur:fresh()});}f.pop_back();for(auto &[i,x]:z)set(i,x);}
 static Form constant(bool x){Form z;z.c=x;return z;}
 Form prod(Form const&a,Form const&b){if(!a.n)return a.c?b:a;if(!b.n)return b.c?a:b;if(a.sameSupport(b))return a.c==b.c?a:constant(0);return products.multiply(a,b,[&](){return fresh();});}
 U witness(Form const&p,U forbid)const{for(U i=0;i<q.size();++i)if(i!=forbid&&q[i]==p)return i;return U(q.size());}
 // Fingerprints shortlist only; exact parity comparison never allocates atoms.
 static uint64_t atomTag(uint64_t x){x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
 static uint64_t tag(Form const&a){uint64_t v=a.c?0x9e3779b97f4a7c15ULL:0;for(unsigned i=0;i<a.n;i++)v^=atomTag(a.a[i]);return v;}
 static bool parity(Form const&a,Form const&b,Form const&p){
   if((a.c^b.c)!=p.c)return false;
   unsigned i=0,j=0,k=0;
   while(i<a.n||j<b.n){
     if(i<a.n&&j<b.n&&a.a[i]==b.a[j]){++i;++j;continue;}
     auto x=(j==b.n||(i<a.n&&a.a[i]<b.a[j]))?a.a[i++]:b.a[j++];
     if(k==p.n||p.a[k++]!=x)return false;
   }
   return k==p.n;
 }
 optional<pair<U,U>> pairWitness(Form const&p,U forbid){
   if(!pairs)return nullopt;
   // Reuse bucket capacity across product queries. Index tags by wire.
   idx.clear(); wireTags.resize(q.size());
   auto t=tag(p);
   for(U i=0;i<q.size();++i)if(i!=forbid){auto ti=tag(q[i]);wireTags[i]=ti;idx.emplace_back(ti,i);}
   sort(idx.begin(),idx.end());
   for(U i=0;i<q.size();++i)if(i!=forbid){auto k=t^wireTags[i];
     for(auto j=lower_bound(idx.begin(),idx.end(),make_pair(k,i+1));j!=idx.end()&&j->first==k;++j)
       if(parity(q[i],q[j->second],p))return make_pair(i,j->second);
   }
   return nullopt;
 }
 vector<pair<uint64_t,U>> idx;vector<uint64_t> wireTags;
 optional<Gate> step(Gate g,uint8_t c,uint8_t scope){tail.reset();int t=g.op&127;if(g.op==129){enter(scope==0?0:c);return g;}if(g.op==1){exit();return g;}if(scope==0||t>=64&&t!=80)return g;if(t==80){assign(g.a,constant(0),c);return g;}if(t==18){assign(g.a,constant(0),c);return g;}if(c==0)return nullopt;
 Gate h=g;auto change=[&](int op,U a=0,U b=0,U z=0){h.op=op|(g.op&128);h.a=a;h.b=b;h.t=z;};auto flip=[&](U i,Form const&x){assign(i,sum(q[i],x),c);};
 switch(t){case 0:return h;case 16:case 32:case 48:{U a[3]={g.a,g.b,g.t},s[3]={};int n=(t>>4)&3,j=0;for(int i=0;i<n;i++){auto x=q[a[i]];if(!x.n){if(!x.c)return nullopt;continue;}bool dup=false;for(int k=0;k<j;k++)if(x.sameSupport(q[s[k]])){if(x.c!=q[s[k]].c)return nullopt;dup=true;}if(!dup)s[j++]=a[i];}
 if(j==3){
   for(int k=0;k<3;++k){
     U rest=s[k]; Form p=prod(q[s[(k+1)%3]],q[s[(k+2)%3]]);
     if(!p.n){++reused_ccz;if(!p.c)return nullopt;change(16,rest);return h;}
     if(p.sameSupport(q[rest])){++reused_ccz;if(p.c!=q[rest].c)return nullopt;change(16,rest);return h;}
     U w=witness(p,rest);
     if(w<q.size()){++reused_ccz;change(32,w,rest);return h;}
   }
   for(int k=0;k<3;++k){
     U rest=s[k];Form p=prod(q[s[(k+1)%3]],q[s[(k+2)%3]]);
     if(auto w=pairWitness(p,U(q.size()))){
       auto phaseTerm=[&](U i){if(i==rest)change(16,rest);else change(32,i,rest);};
       ++pair_ccz;phaseTerm(w->second);tail=h;phaseTerm(w->first);return h;
     }
   }
 }
 change(j<<4,s[0],s[1],s[2]);return h;}
 case 17:flip(g.a,constant(1));return h;
 case 33:{auto a=q[g.a];if(!a.n&&!a.c)return nullopt;if(!a.n&&a.c)change(17,g.b);flip(g.b,a);return h;}
 case 34:{auto a=q[g.a],b=q[g.b];if(a==b)return nullopt;assign(g.a,b,c);assign(g.b,a,c);return h;}
 case 49:{auto a=q[g.a],b=q[g.b];Form p=prod(a,b);if(!p.n&&!p.c)return nullopt;if(!p.n&&p.c)change(17,g.t);else if(!a.n||!b.n||a==b)change(33,!a.n?g.b:g.a,g.t);else {U w=witness(p,g.t);if(w<q.size()){++reused_ccx;change(33,w,g.t);}else if(auto v=pairWitness(p,g.t)){++pair_ccx;change(33,v->second,g.t);tail=h;change(33,v->first,g.t);}}flip(g.t,p);return h;}
 case 50:{auto a=q[g.a],b=q[g.b],d=q[g.t];if((!a.n&&!a.c)||b==d)return nullopt;if(!a.n&&a.c){change(34,g.b,g.t);assign(g.b,d,c);assign(g.t,b,c);}else{Form delta=prod(a,sum(b,d));assign(g.b,sum(b,delta),c);assign(g.t,sum(d,delta),c);}return h;}
 default:abort();}
 }
};
struct Optimizer{Abstract a;Affine f;Optimizer(Reader&r):a(r.Q,r.B),f(r.Q){for(U i=0;i<r.Q;i++)a.v[i]=0;for(auto p:r.regs){U n,l;memcpy(&n,p.ptr,4);memcpy(&l,p.ptr+4,4);for(U k=0;k<l;k++){U x;memcpy(&x,p.ptr+8+n+k*4,4);if(x>>31){a.v[x&0x7fffffff]=2;f.q[x&0x7fffffff]=f.fresh();}}}}
 optional<Gate> step(Gate g){uint8_t c=g.op&128?a.cond(g.cond):1;auto h=f.step(g,c,a.f.back().mode);if(!h)return nullopt;if(f.tail){a.step(g);return h;}return a.step(*h);}
};
