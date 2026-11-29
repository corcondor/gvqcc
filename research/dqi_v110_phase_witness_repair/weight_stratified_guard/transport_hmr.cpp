#include "native.hpp"
// Emit a small exact patch, using the unchanged original frozen scope.
int main(int argc,char**argv) {
 if(argc!=2)return 2;
 Reader r(argv[1]);
 set<L> selected;{ifstream f("adopted_hmr_positions.txt");for(L i;f>>i;)selected.insert(i);}
 assert(selected.size()==24);
 const L lo=*selected.begin(),hi=*selected.rbegin()+1;
 vector<Gate> main,move;
 vector<pair<L,U>> st,scope_at_begin;
 set<U> qs,bs;
 for(L i=0;i<hi;i++) {
   auto g=r.read(i);
   U k=g.op&127,ar=(g.op>>4)&3;
   if(i==lo)scope_at_begin=st;
   if(i>=lo) {
      if(ar>0)assert(!qs.count(g.a));
      if(ar>1)assert(!qs.count(g.b));
      if(ar>2)assert(!qs.count(g.t));
      if(g.op&128)assert(!bs.count(g.cond&0x7fffffff));
      if(g.op&64)assert(!bs.count(g.bit));
      if(selected.count(i)) {
        assert(g.op==80&&st==scope_at_begin&&st.size()==1);
        move.push_back(g);
        assert(qs.insert(g.a).second&&bs.insert(g.bit).second);
      }else{
        // Other RNG draws are not crossed.
        assert(k!=80&&k!=18);
        main.push_back(g);
      }
   }
   if(g.op==129)st.emplace_back(i,g.cond);
   if(g.op==1){assert(st.size());st.pop_back();}
 }
 assert(st==scope_at_begin&&move.size()==24);
 main.insert(main.end(),move.begin(),move.end());
 assert(main.size()==hi-lo);
 cout<<lo<<" "<<hi<<" "<<main.size()<<" "<<r.B<<"\n";
 for(auto x:main)cout<<int(x.op)<<" "<<x.a<<" "<<x.b<<" "<<x.t<<" "<<x.bit<<" "<<x.cond<<"\n";
}
