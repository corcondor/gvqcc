#include "native.hpp"
int main(int argc,char**argv) {
  if(argc!=4)return 2;
  Reader r(argv[1]); L lo=stoull(argv[2]), hi=stoull(argv[3]);
  vector<pair<L,U>> st;
  for(L i=0;i<hi;i++){
    auto g=r.read(i);
    if(i==lo) {
      for(auto [j,b]:st)cout<<"active "<<j<<" "<<b<<"\n";
      cout<<"local scope/quantum changes\n";
    }
    if(i>=lo && (g.op==33 || g.op==129 || g.op==1)){
      cout<<i<<" "<<int(g.op)<<" "<<g.a<<" "<<g.b<<" cond "<<g.cond;
      if(!st.empty())cout<<" parent "<<st.back().first<<" "<<st.back().second;
      cout<<"\n";
    }
    if(g.op==129)st.emplace_back(i,g.cond);
    if(g.op==1){assert(!st.empty());st.pop_back();}
  }
}
