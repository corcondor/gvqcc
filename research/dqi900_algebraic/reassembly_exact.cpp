#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
using U=uint64_t;
struct Basis{
 std::array<U,64>v{},c{};
 void add(U x,U z){while(x){int p=63-__builtin_clzll(x);if(v[p]){x^=v[p];z^=c[p];}else{v[p]=x;c[p]=z;return;}}}
 bool solve(U x,U&z)const{z=0;while(x){int p=63-__builtin_clzll(x);if(!v[p])return false;x^=v[p];z^=c[p];}return true;}
};
int main(int argc,char**argv){if(argc!=3)return 2;std::ifstream f(argv[1]);std::ofstream out(argv[2]);std::array<U,17>S;for(auto&v:S)f>>v;
 for(int group=0;group<3;group++){
  int n;f>>n;Basis initial;for(int i=0;i<n;i++){U v;f>>v;initial.add(v,1ull<<i);}U t0,t1;f>>t0>>t1;U targets[3]={t0,t1,t0^t1};bool found[3]={};int count=0;U left=0;unsigned previous=0;
  for(unsigned k=1;k<65536&&count<2;k++){unsigned gray=k^(k>>1),bit=__builtin_ctz(gray^previous);left^=S[1+bit];previous=gray;Basis b=initial;for(int i=0;i<16;i++)b.add(left&S[1+i],1ull<<(n+i));
   for(int j=0;j<3;j++)if(!found[j]){U certificate;if(b.solve(targets[j],certificate)){unsigned right=certificate>>n;U correction=certificate&((1ull<<n)-1);if(!right)continue;found[j]=true;count++;out<<group<<" "<<j<<" "<<gray<<" "<<right<<" "<<correction<<"\n";std::cout<<"found group="<<group<<" target="<<j<<" left="<<gray<<" right="<<right<<std::endl;}}
  }
  std::cout<<"group="<<group<<" independent_target_directions="<<count<<std::endl;
 }
}
