#include "vendor/native.hpp"
bool eq(Gate a,Gate b){return a==b;}
Gate getgate(istream&f){char data[21];f.read(data,21);assert(f);Gate g;g.op=(unsigned char)data[0];memcpy(&g.a,data+1,4);memcpy(&g.b,data+5,4);memcpy(&g.t,data+9,4);memcpy(&g.bit,data+13,4);memcpy(&g.cond,data+17,4);return g;}
int main(int argc,char**argv){assert(argc==4);Reader r(argv[1]);ifstream f(argv[2],ios::binary);assert(f);char magic[8];f.read(magic,8);assert(string(magic,8)=="QPT90001");L np;f.read((char*)&np,8);Writer w(r,r.B);
 L at=0,pi=0,paid=0;for(L j=0;j<np;j++){L index;U n;f.read((char*)&index,8);f.read((char*)&n,4);Gate old=getgate(f);
  while(at<index){auto g=r.read(at++);w.put(g);paid+=((g.op&48)==48);}
  assert(at==index&&eq(r.read(at),old));at++;
  for(U k=0;k<n;k++){auto g=getgate(f);w.put(g);paid+=((g.op&48)==48);}pi++;
 }
 while(at<r.counts[0]){auto g=r.read(at++);w.put(g);paid+=((g.op&48)==48);}
 assert(f.peek()==EOF&&pi==np&&w.ops.size()<=499000000&&paid<=317958);w.write(argv[3]);
 cout<<"{\"quantum_width\":"<<r.Q<<",\"classical_bits\":"<<r.B<<",\"operations\":"<<w.ops.size()<<",\"static_paid\":"<<paid<<",\"patches\":"<<np<<"}\n";
}
