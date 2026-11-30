#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using U=uint64_t;
struct Basis{std::array<U,64>v{},c{};
 bool add(U x,U&z){while(x){int p=63-__builtin_clzll(x);if(v[p]){x^=v[p];z^=c[p];}else{v[p]=x;c[p]=z;return true;}}return false;}
 bool solve(U x,U&z)const{z=0;while(x){int p=63-__builtin_clzll(x);if(!v[p])return false;x^=v[p];z^=c[p];}return true;}};
struct Product{unsigned a,b,s,v;};
int main(int argc,char**argv){if(argc!=3)return 2;std::ifstream f(argv[1]);std::ofstream out(argv[2]);std::array<U,17>S;std::array<U,9>old;std::array<unsigned,6>T;for(auto&v:S)f>>v;for(auto&v:old)f>>v;for(auto&v:T)f>>v;
 for(unsigned h=1;h<512;h++){
  bool ok=true;for(unsigned t:T)if(__builtin_parity(h&t))ok=false;if(!ok)continue;
  int pivot=__builtin_ctz(h);std::vector<unsigned>H;for(int i=0;i<9;i++)if(i!=pivot)H.push_back((1u<<i)^((h>>i&1)?(1u<<pivot):0));
  Basis full;for(int i=0;i<17;i++){U z=1ull<<i;full.add(S[i],z);}for(int i=0;i<8;i++){U v=0;for(int j=0;j<9;j++)if(H[i]>>j&1)v^=old[j];U z=1ull<<(17+i);full.add(v,z);}
  Basis available;std::vector<Product>products;U left=0;unsigned previous=0;
  for(unsigned k=1;k<65536;k++){
   unsigned gray=k^(k>>1);left^=S[1+__builtin_ctz(gray^previous)];previous=gray;Basis b=full;
   for(int j=0;j<16;j++){U z=1ull<<(25+j);if(!b.add(left&S[1+j],z)){
     unsigned right=z>>25,coeff=(z>>17)&255,v=0;for(int i=0;i<8;i++)if(coeff>>i&1)v^=H[i];if(!v)continue;
     U cert=1ull<<products.size();if(available.add(v,cert)){products.push_back({gray,right,unsigned(z&131071),v});}
   }}
   bool covers=true;for(unsigned t:T){U z;if(!available.solve(t,z))covers=false;}
   if(covers){out<<h<<" "<<products.size()<<"\n";for(auto p:products)out<<p.a<<" "<<p.b<<" "<<p.s<<" "<<p.v<<"\n";for(unsigned t:T){U z;available.solve(t,z);out<<z<<"\n";}std::cout<<"FOUND hyperplane="<<h<<" products="<<products.size()<<std::endl;return 0;}
  }
  std::cout<<"hyperplane="<<h<<" available_rank="<<products.size()<<" no cover\n"<<std::flush;
 }
 out<<"none\n";
}
