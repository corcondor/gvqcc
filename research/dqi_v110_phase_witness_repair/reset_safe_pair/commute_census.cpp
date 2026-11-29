// Census for strictly commuting cancellation of unconditionally gated CCX / CCZ.
#include "native.hpp"
int main(int argc,char**argv) {
 if(argc!=2)return 2; Reader r(argv[1]);
 vector<L>w(r.Q), use(r.Q);
 L scope=0,hits=0, check=0; unordered_map<L,L> prev;
 for(L i=1;i<=r.counts[0];++i){
   auto g=r.read(i-1);int t=g.op&127;
   if(t==1){scope=i;continue;}
   if(t==49||t==48){
     if(!(g.op&128)){
       auto a=g.a,b=g.b,c=g.t;if(a>b)swap(a,b);
       if(t==48){if(b>c)swap(b,c);if(a>b)swap(a,b);}
       L k=(L(t)<<48)|(L(a)<<32)|(L(b)<<16)|c,obstacle=max({scope,w[a],w[b],t==49?use[c]:w[c]});
       L &p=prev[k]; if(p>obstacle){cout<<p-1<<' '<<i-1<<' '<<t<<'\n';p=0;++hits;}else p=i;
       ++check;
     }
     // Keep all original dependencies after accepting a pair. This may miss
     // opportunities but never creates a false commuting path.
     use[g.a]=use[g.b]=i;
     if(t==49)w[g.t]=i;else use[g.t]=i;
   }else if(t==17||t==18||t==80||t==16){if(t!=16)w[g.a]=i;if(t!=17)use[g.a]=i;}
   else if(t==32){use[g.a]=use[g.b]=i;}
   else if(t==33){use[g.a]=w[g.b]=i;}
   else if(t==34){use[g.a]=use[g.b]=w[g.a]=w[g.b]=i;}
   else if(t==50){use[g.a]=use[g.b]=use[g.t]=w[g.b]=w[g.t]=i;}
   else if(t==0||t==64||t==65||t==66){}
   else abort();
 }
 cerr<<"paid audited "<<check<<"; cancellable pairs "<<hits<<'\n';
}
