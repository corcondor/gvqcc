#include "vendor/native.hpp"
Gate getgate(istream&f){char data[21];f.read(data,21);assert(f);Gate g;g.op=(unsigned char)data[0];memcpy(&g.a,data+1,4);memcpy(&g.b,data+5,4);memcpy(&g.t,data+9,4);memcpy(&g.bit,data+13,4);memcpy(&g.cond,data+17,4);return g;}
int main(int argc,char**argv){assert(argc==4||argc==5);Reader r(argv[1]);
 auto emit=[&](string path,bool reference){r.reset();ifstream f(argv[2],ios::binary);assert(f);char magic[8];f.read(magic,8);assert(string(magic,8)=="QPT90001");L np;f.read((char*)&np,8);Writer w(r,r.B+1);
  L at=0,pi=0,paid=0,erasures=0;auto put=[&](Gate g){w.put(g);paid+=((g.op&48)==48);};
  for(L j=0;j<np;j++){L index;U n;f.read((char*)&index,8);f.read((char*)&n,4);Gate old=getgate(f);vector<Gate>nw;for(U k=0;k<n;k++)nw.push_back(getgate(f));
   while(at<index)put(r.read(at++));
   assert(at==index&&r.read(at)==old);at++;
   bool erasure=n==3&&(nw[0].op&127)==80&&nw[0].a==old.t&&nw[0].bit==r.B&&nw[1].op==160&&nw[1].cond==r.B&&nw[2].op==64&&nw[2].bit==r.B;
   if(erasure){assert((old.op&127)==49);erasures++;}
   if(!reference){for(auto g:nw)put(g);}else {put(old);if(erasure){put(nw[0]);put(nw[2]);}}
   pi++;
  }
  while(at<r.counts[0])put(r.read(at++));
  // Use and clear the extra bit even when no erasures were found. Native
  // requires the maximum declared index to occur in the stream.
  Gate clear;clear.op=64;clear.bit=r.B;put(clear);
  assert(f.peek()==EOF&&pi==np&&w.ops.size()<=499000000&&paid<=317958);w.write(path);
  ostringstream info;info<<"{\"quantum_width\":"<<r.Q<<",\"classical_bits\":"<<r.B+1<<",\"operations\":"<<w.ops.size()<<",\"static_paid\":"<<paid<<",\"patches\":"<<np<<",\"hmr_product_erasures\":"<<erasures<<",\"coupled_reference\":"<<(reference?"true":"false")<<"}\n";
  if(reference){ofstream j(path+".json");j<<info.str();assert(j);}else cout<<info.str();
 };
 emit(argv[3],false);if(argc==5)emit(argv[4],true);
}
