#include "native.hpp"
int main(int n,char**v){
 if(n!=2)return 2;
 Reader r(v[1]);set<L> starts={437139154,437159023};
 bool active=false;
 for(L i=0;i<r.counts[0];i++){
   auto g=r.read(i); unsigned k=g.op&127;
   if(active && ((g.op&128)&&g.cond==49140))
     cout<<"reader "<<i<<" "<<+g.op<<" "<<g.a<<" "<<g.b<<" "<<g.t<<" "<<g.bit<<" "<<g.cond<<"\n";
   if(active && ((g.op&64)&&g.bit==49140))
     cout<<"write-or-use "<<i<<" "<<+g.op<<" "<<g.a<<" "<<g.b<<" "<<g.t<<" "<<g.bit<<" "<<g.cond<<"\n";
   if((g.op&64)&&g.bit==49140 && !(g.op&128) && k!=66)active=false;
   if(starts.count(i)){assert(g.op==80&&g.bit==49140);active=true;cout<<"start "<<i<<" "<<g.a<<"\n";}
 }
}
