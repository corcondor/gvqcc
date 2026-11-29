#include "native.hpp"
int main(int argc,char**argv){
 if(argc!=2)return 2;
 Reader r(argv[1]);constexpr L lo=777600000,hi=777725000;
 for(L i=0;i<hi;i++){
  auto g=r.read(i);
  if(i<lo)continue;
  assert(g.op==33||g.op==49);
  cout<<int(g.op)<<" "<<g.a<<" "<<g.b<<" "<<g.t<<"\n";
 }
}
