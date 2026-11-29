#include "native.hpp"
int main(int argc,char**argv){
 if(argc!=2)return 2;
 Reader r(argv[1]); 
 vector<pair<L,L>> spans={{777600000,777725000},{778225000,778350000}};
 vector<array<L,128>> hist(spans.size());
 vector<set<U>> inputs(spans.size()), resets(spans.size()), touches(spans.size());
 vector<pair<L,U>> st;
 for(L i=0;i<spans.back().second;i++){
  auto g=r.read(i);U k=g.op&127, ar=(g.op>>4)&3;
  for(U j=0;j<spans.size();j++)if(i>=spans[j].first&&i<spans[j].second){
   hist[j][k]++;
   if(ar>0)touches[j].insert(g.a);
   if(ar>1)touches[j].insert(g.b);
   if(ar>2)touches[j].insert(g.t);
   if(k==80||k==18){resets[j].insert(g.a);if(k==80)inputs[j].insert(g.bit);}
   if(i==spans[j].first){cout<<"outer"; for(auto [i0,b]:st)cout<<" "<<i0<<":"<<b;cout<<"\n";}
  }
  if(g.op==129)st.emplace_back(i,g.cond);
  if(g.op==1){assert(st.size());st.pop_back();}
 }
 for(U j=0;j<spans.size();j++){
  auto [x,y]=spans[j];cout<<"span "<<x<<" "<<y<<" touched "<<touches[j].size()<<" reset_qubits "<<resets[j].size()<<" HMR_bits "<<inputs[j].size()<<" opcodes";
  for(int i=0;i<128;i++)if(hist[j][i])cout<<" "<<i<<":"<<hist[j][i];cout<<"\n";
 }
}
