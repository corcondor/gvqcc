#include "native.hpp"
int main(int argc,char**argv){
 if(argc!=2)return 2;
 Reader r(argv[1]); L lo=777600000,hi=778350000;
 vector<pair<L,U>> st;
 map<pair<U,U>,L> counts;
 for(L i=0;i<hi;i++){
   auto g=r.read(i);U k=g.op&127;
   if(i>=lo && (i<777725000||i>=778225000)){
      if(k==17||k==18||k==33||k==34||k==49||k==50||k==80){
        assert(st.size());
        cout<<i<<" "<<unsigned(g.op)<<" "<<g.a<<" "<<g.b<<" "<<g.t<<" "<<g.bit<<" "<<g.cond;
        for(auto [at,cond]:st)cout<<" "<<at<<":"<<cond;cout<<"\n";
        counts[{st.size(),g.op}]++;
      }
   }
   if(g.op==129)st.emplace_back(i,g.cond);
   if(g.op==1){assert(st.size());st.pop_back();}
 }
 for(auto [kk,num]:counts)cerr<<kk.first<<" "<<kk.second<<" "<<num<<"\n";
}
