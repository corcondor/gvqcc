
#include "native.hpp"
#include "stream.hpp"
int main(int argc,char**argv){
 assert(argc==4);Reader r(argv[1]);
 vector<unsigned char> drop(r.counts[1]);
 ifstream f(argv[2],ios::binary);f.read((char*)drop.data(),drop.size());assert(f&&f.peek()==EOF);
 array<L,9> c;copy(r.counts,r.counts+9,c.begin());L j=0,removed=0;
 for(L i=0;i<r.counts[0];i++){
  auto x=r.read(i);
  if((x.op&127)>=48&&(x.op&127)<=50){if(drop[j]){c[0]--;c[1]--;if(x.op&128)c[5]--;removed++;}j++;}
 }
 assert(j==drop.size());r.reset();StreamWriter w(r,c,argv[3]);j=0;
 for(L i=0;i<r.counts[0];i++){
  auto x=r.read(i);
  if((x.op&127)>=48&&(x.op&127)<=50&&drop[j++])continue;
  w.put(x);
 }
 assert(j==drop.size());w.finish();cout<<"Q "<<r.Q<<" B "<<r.B<<" ops "<<c[0]<<" static_paid "<<c[1]<<" removed "<<removed<<"\n";
}
