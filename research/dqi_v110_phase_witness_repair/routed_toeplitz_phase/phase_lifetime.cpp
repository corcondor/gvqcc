// Conservative scan for a live CCX product observed only as phase.
// Eligible producers and HMR/CCX endpoints have the same lexical guard
// snapshot. Phase taps may run in nested descendants, whose
// activation implies the producer scope. Other reads and operand writes
// remain hard barriers.
#include "native.hpp"
struct Pending{L idx=0;U a=0,b=0;L taps=0,price=0,guard=0;size_t depth=0;};
int main(int argc,char**argv){
 if(argc!=2)return 2;
 Reader r(argv[1]);vector<Pending> p(r.Q);vector<L>w(r.Q);
 vector<L> scopes{0};L closes=0,hmr=0,reset=0,taps=0;L promoted=0;
 auto kill=[&](U x){p[x].idx=0;};auto mutate=[&](U x,L i){kill(x);w[x]=i;};
 auto valid=[&](Pending t){return t.idx>max(w[t.a],w[t.b]) && t.depth<scopes.size() && scopes[t.depth]==t.guard;};
 auto read=[&](U x){kill(x);};
 for(L i=1;i<=r.counts[0];++i){
    Gate g=r.read(i-1);int t=g.op&127;bool conditional=g.op&128;
    if(g.op==129){scopes.push_back(i);continue;}
    if(g.op==1){assert(scopes.size()>1);scopes.pop_back();continue;}
    switch(t){
    case 49:{
      auto x=g.a,y=g.b;if(x>y)swap(x,y);
      auto z=p[g.t];
      if(!conditional&&valid(z)&&z.guard==scopes.back()&&z.a==x&&z.b==y&&z.taps&&z.price<2){
        ++closes;taps+=z.taps;cout<<"pair "<<z.idx-1<<' '<<i-1<<' '<<g.t<<" taps "<<z.taps<<" phase price "<<z.price<<'\n';
      }
      read(x);read(y);mutate(g.t,i);
      if(!conditional&&x!=y&&g.t!=x&&g.t!=y){p[g.t]={i,x,y,0,0,scopes.back(),scopes.size()-1};++promoted;}
      break;
    }
    case 80:case 18:{
      auto z=p[g.a];
      if(!conditional&&valid(z)&&z.guard==scopes.back()&&z.price==0){
        if(t==80)++hmr;else ++reset;
        taps+=z.taps;
        cout<<(t==80?"hmr ":"reset ")<<z.idx-1<<' '<<i-1<<' '<<g.a<<" taps "<<z.taps<<" phase price "<<z.price<<'\n';
      }
      mutate(g.a,i);break;
    }
    case 16:{
      auto&z=p[g.a];if(valid(z))++z.taps;else kill(g.a);
      break;
    }
    case 32:{
      auto tap=[&](U x,U y){auto&z=p[x];if(valid(z)){++z.taps;z.price+=y!=z.a&&y!=z.b;}else kill(x);};
      tap(g.a,g.b);tap(g.b,g.a);break;
    }
    case 48:read(g.a);read(g.b);read(g.t);break;
    case 17:mutate(g.a,i);break;
    case 33:read(g.a);mutate(g.b,i);break;
    case 34:mutate(g.a,i);mutate(g.b,i);break;
    case 50:read(g.a);mutate(g.b,i);mutate(g.t,i);break;
    case 0:case 64:case 65:case 66:break;
    default:cerr<<"unexpected op "<<t<<'\n';return 3;
    }
 }
 assert(scopes.size()==1);
 cerr<<"unconditional CCX origins "<<promoted<<" phase-observed pairs "<<closes<<" HMR seams "<<hmr<<" reset seams with hidden outcome "<<reset<<" phase taps "<<taps<<'\n';
}
