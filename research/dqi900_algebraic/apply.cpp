#include "../dqi900_score/vendor/native.hpp"
Gate getgate(istream&f){Gate g;g.op=f.get();for(U*p:{&g.a,&g.b,&g.t,&g.bit,&g.cond})f.read((char*)p,4);assert(f);return g;}
int main(int argc,char**argv){assert(argc==4);Reader r(argv[1]);ifstream f(argv[2],ios::binary);char magic[8];f.read(magic,8);assert(string(magic,8)=="QBR90001");L n;f.read((char*)&n,8);Writer w(r,r.B);L at=0,paid=0,hmr=0,scopes=0;
 auto put=[&](Gate g){w.put(g);paid+=((g.op&48)==48);hmr+=((g.op&127)==80);scopes+=((g.op&127)==1);};
 for(L i=0;i<n;i++){L lo,hi,len;f.read((char*)&lo,8);f.read((char*)&hi,8);f.read((char*)&len,8);assert(lo>=at&&hi>lo);while(at<lo)put(r.read(at++));for(;at<hi;at++){auto g=r.read(at);assert(g.op==33||g.op==34||g.op==49);}for(L j=0;j<len;j++){auto g=getgate(f);assert(g.op==33||g.op==34||g.op==49);assert(g.a<900&&g.b<900&&g.t<900);put(g);}}
 while(at<r.counts[0])put(r.read(at++));assert(f.peek()==EOF&&w.ops.size()<=r.counts[0]&&paid<=317958);w.write(argv[3]);
 cout<<"{\"width\":900,\"classical_bits\":"<<r.B<<",\"operations\":"<<w.ops.size()<<",\"static_paid\":"<<paid<<",\"HMR\":"<<hmr<<",\"scope_gates\":"<<scopes<<",\"patches\":"<<n<<"}\n";
}
