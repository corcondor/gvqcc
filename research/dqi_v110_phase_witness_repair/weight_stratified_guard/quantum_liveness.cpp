#include "native.hpp"
// Conservative lexical operand/target lifetime, not a cache or ancilla proof.
int main(int argc,char**argv){
 if(argc<4)return 2;
 Reader r(argv[1]);
 L lo=stoull(argv[2]),hi=stoull(argv[3]);
 vector<L> touch(r.Q,0), writes(r.Q,0), first(r.Q,~L(0)),last(r.Q,0);
 auto q=[&](U id,L k,bool wr){assert(id<r.Q);++touch[id];if(wr)++writes[id];first[id]=min(first[id],k);last[id]=k;};
 for(L i=0;i<hi;i++){
   auto g=r.read(i); if(i<lo)continue;
   U k=g.op&127,arity=(g.op>>4)&3;
   // Target flags for the tape's basis maps. Scope and phases never mark q writes.
   if(arity>0)q(g.a,i,k==17||k==18||k==34||k==80);
   if(arity>1)q(g.b,i,k==33||k==34||k==50);
   if(arity>2)q(g.t,i,k==49||k==50);
 }
 auto pos=[](auto const&v){return count_if(v.begin(),v.end(),[](auto x){return x>0;});};
 cout<<"{\"begin\":"<<lo<<",\"end\":"<<hi<<",\"qubits\":"<<r.Q
     <<",\"any_touch\":"<<pos(touch)<<",\"basis_writes\":"<<pos(writes)<<"}\n";
}
