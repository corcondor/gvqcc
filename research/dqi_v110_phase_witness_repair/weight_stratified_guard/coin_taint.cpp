#include "native.hpp"
// Exact op boundaries, conservative (OR) classical dependency propagation.
// No assertions about finite-field values; never treats a possibly visiting
// measured/frozen scope as uniform.
int main(int argc,char**argv){
 if(argc!=2)return 2;
 Reader r(argv[1]);constexpr L first=393210989,last=393211013;
 vector<U> b(r.B,0),st{0}; vector<bool> guarded{false};
 array<L,24> phase{},value{},rng{},classical{};array<L,24> first_value{},first_phase{};
 auto count=[&](array<L,24>&l,U s,L i,array<L,24>*f=nullptr){
  while(s){auto j=__builtin_ctz(s);s&=s-1;l[j]++;if(f&&(*f)[j]==0)(*f)[j]=i;}
 };
 for(L i=0;i<r.counts[0];i++){
  auto g=r.read(i);U k=g.op&127;
  if(g.op==129){st.push_back(st.back()|b[g.cond&0x7fffffff]);guarded.push_back(true);continue;}
  if(g.op==1){st.pop_back();guarded.pop_back();continue;}
  if(i<first)continue;
  U c=st.back()|((g.op&128)?b[g.cond&0x7fffffff]:0);
  const bool conditional=guarded.back()||!!(g.op&128);
  if(k==80){ // HMR target reset, result newly measured if active
    if(i<last){assert(g.op==80);b[g.bit]|=1u<<(i-first);}
    else {count(rng,c,i);count(value,c,i,&first_value);if(!conditional)b[g.bit]=0;else b[g.bit]|=c;}
  }else if(k==18){count(rng,c,i);count(value,c,i,&first_value);}
  else if(k==17||k==33||k==34||k==49||k==50)count(value,c,i,&first_value);
  else if(k==0||k==16||k==32||k==48)count(phase,c,i,&first_phase);
  else if(k==64||k==65||k==66){
    count(classical,c,i);
    if((k==64||k==65)&&!conditional)b[g.bit]=0;
    else b[g.bit]|=c;
  }else assert(!c);
 }
 cout<<"[\n";
 for(U j=0;j<24;j++){
  if(j)cout<<",\n";
  cout<<"{\"j\":"<<j<<",\"may_phase\":"<<phase[j]<<",\"may_value\":"<<value[j]<<",\"may_rng_branch\":"<<rng[j]
  <<",\"may_classical\":"<<classical[j]<<",\"first_may_value\":"<<first_value[j]<<",\"first_may_phase\":"<<first_phase[j]<<"}";
 }
 cout<<"\n]\n";
}
