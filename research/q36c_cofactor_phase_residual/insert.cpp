// Insert only phase gates into the complete child KMB. No HMR or data changes.
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <algorithm>
#include <array>
#include <fstream>
#include <stdexcept>
struct F{u64 at;char kind;u32 a,b,c;};
struct I{size_t pos;std::vector<u8> v;};
int main(int argc,char**argv){
  if(argc!=5)return 2;
  Kmb K;K.load(argv[1]);std::ifstream in(argv[2]);std::vector<F> fs;F f;
  while(in>>f.at>>f.kind>>f.a>>f.b>>f.c)fs.push_back(f);
  if(!in.eof()||fs.empty())return 3;
  u32 m=std::stoul(argv[3]);if(m>=K.nb)return 3;
  std::sort(fs.begin(),fs.end(),[](auto&a,auto&b){return a.at<b.at;});
  std::array<std::vector<I>,10> edits;std::array<u64,10> extra{};
  KDec d(K);KOp o;size_t k=0;int depth=0;
  while(d.i<K.nops){
    if(k<fs.size()&&fs[k].at==d.i){
      if(depth!=0)throw std::runtime_error("cut in conditional scope");
      std::array<std::vector<u8>,10> a;
      auto byte=[&](int s,u8 x){a[s].push_back(x);};
      auto word=[&](int s,u32 x){for(int j=0;j<4;j++)byte(s,u8(x>>(8*j)));};
      auto neg=[&](u32 b){byte(1,OP_NEG|128);word(9,b);};
      auto z=[&](u32 q,u32 b){if(q>=K.nq)throw std::runtime_error("invalid wire");byte(1,OP_Z|128);word(7,q);word(9,b);};
      auto cz=[&](u32 q,u32 r,u32 b){if(q>=K.nq||r>=K.nq||q==r)throw std::runtime_error("invalid wires");byte(1,OP_CZ|128);word(5,q);word(6,r);word(9,b);};
      while(k<fs.size()&&fs[k].at==d.i){
        auto x=fs[k++];
        if(x.kind=='N')neg(m);
        else if(x.kind=='Q')z(x.a,m);
        else if(x.kind=='C')cz(x.a,x.b,m);
        else if(x.kind=='T'){
          if(x.a>=K.nq||x.b>=K.nq||x.c>=K.nq||x.a==x.b||x.a==x.c||x.b==x.c)throw std::runtime_error("invalid cubic");
          byte(1,OP_CCZ|128);word(2,x.a);word(3,x.b);word(4,x.c);word(9,m);
        }
        else if(x.kind=='H'||x.kind=='J'){
          if(x.a>=K.nb)throw std::runtime_error("invalid history bit");
          byte(1,OP_POP|128);word(9,m);
          if(x.kind=='H')neg(x.a);else z(x.b,x.a);
          byte(1,OP_POP);
        }else return 3;
      }
      for(int s=1;s<=9;s++)if(!a[s].empty()){extra[s]+=a[s].size();edits[s].push_back({d.c[s],std::move(a[s])});}
    }
    d.next(o);
    if(o.base==OP_POP)depth+=(o.op&128)?1:-1;
    if(depth<0)return 4;
  }
  if(k!=fs.size()||depth)return 4;
  u8 hdr[104];memcpy(hdr,K.d.data(),104);u64 h[9];memcpy(h,hdr+32,72);
  h[0]+=extra[1];h[1]+=extra[2]/4;h[2]+=extra[5]/4;h[3]+=extra[7]/4;h[4]+=extra[8]/4;h[5]+=extra[9]/4;memcpy(hdr+32,h,72);
  FILE*out=fopen(argv[4],"wb");if(!out)return 3;
  auto wr=[&](const void*p,size_t n){if(n&&fwrite(p,1,n,out)!=n)throw std::runtime_error("write failed");};
  wr(hdr,104);size_t p=104;
  while(p+16<=K.d.size()){
    u64 h2[2];memcpy(h2,&K.d[p],16);p+=16;size_t end=p+h2[1];u64 id=h2[0];if(end>K.d.size())return 4;
    if(id>=1&&id<=9){h2[1]+=extra[id];wr(h2,16);size_t a=p;for(auto&x:edits[id]){if(x.pos<a||x.pos>end)return 4;wr(K.d.data()+a,x.pos-a);wr(x.v.data(),x.v.size());a=x.pos;}wr(K.d.data()+a,end-a);}
    else{wr(h2,16);wr(K.d.data()+p,end-p);}
    p=end;
  }
  if(p!=K.d.size()||fclose(out))return 4;
  printf("INSERTED %zu terms %llu phase ops, preserved all HMR, 900Q\n",fs.size(),(unsigned long long)extra[1]);
}
