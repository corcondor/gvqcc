// Solve the complete-row matrix and reject unsatisfiable four-cell frames.
// Low response of the first 90 mixed gates determines their hu variables.
// The remaining four hu values are exhaustively enumerated.
#include <cstdint>
#include <cassert>
#include <cstring>
using W=uint64_t;
struct V {
 W x[4];
 V& operator^=(const V&y){for(int i=0;i<4;i++)x[i]^=y.x[i];return *this;}
 V operator^(const V& y)const{V u=*this;return u^=y;}
 V operator&(const V& y)const{V u;for(int i=0;i<4;i++)u.x[i]=x[i]&y.x[i];return u;}
 void set(int i){x[i/64]|=W(1)<<(i%64);}
 int test(int i)const{return (x[i/64]>>(i%64))&1;}
 int bit()const{for(int j=0;j<4;j++)if(x[j])return 64*j+__builtin_ctzll(x[j]);return -1;}
};
struct Basis{
 V row[256],coef[256];
 bool add(V r,V &t){
    for(int i;(i=r.bit())>=0;){if(!row[i].test(i)){row[i]=r;coef[i]=t;return true;}r^=row[i];t^=coef[i];}
    return false;
 }
};
struct Row{
 V r[132];bool add(V x,int y){if(y)x.set(131);
    for(int i;(i=x.bit())>=0;){
        if(i==131)return false;
        if(!r[i].test(i)){r[i]=x;return true;}
        x^=r[i];
    }
    return true;
 }
};
V tensor(int u,uint32_t t){
 V x{};
 for(int j=0;j<30;j++)if(t>>j&1)for(int i=0;i<7;i++)if(u>>i&1)x.set(j*7+i);
 return x;
}
extern "C" int score(const V *diff,const V*fixed, const V *data, const V *d4, const uint32_t *g){
 Basis B{},P{};
 V hu[94]{},hv[94]{},C[30]{},L{};
 for(int i=0;i<94;i++){
   const auto u=g[3*i],v=g[3*i+1],t=g[3*i+2];
   V h{},k{};h.set(2*i);k.set(2*i+1);
   if(!B.add(tensor(u,t),h)||!B.add(tensor(v,t),k))return -2;
   if(i<90){
       V d{};d.set(i);
       if(!P.add(tensor(v&7,t),d))return -3;
   }
   L^=tensor(u&v&7,t);
 }
 for(int r=0;r<131;r++){
   V tmp{};if(B.add(diff[r],tmp))return -4;
   for(int i=0;i<94;i++){if(tmp.test(2*i+1))hu[i].set(r);if(tmp.test(2*i))hv[i].set(r);}
 }
 for(int j=0;j<30;j++){
    for(int r=0;r<131;r++)if(data[j].test(r))C[j].set(r);
    for(int i=0;i<94;i++)if(g[3*i+2]>>j&1)C[j]^=hu[i]&hv[i];
 }
 for(int r=131;r<134;r++){
   V t{};if(P.add(d4[r-131]^L,t))return -5;
   Row eq{};
   for(int j=0;j<15;j++){V z{};z.x[0]=fixed[j].x[0];z.x[1]=fixed[j].x[1];z.x[2]=fixed[j].x[2]&7;
       if(!eq.add(z,fixed[j].test(r)))return r;}
   for(int i=0;i<90;i++)if(!eq.add(hu[i],t.test(i)))return r;
   V U[30];memcpy(U,C,sizeof(U));
   for(int i=0;i<90;i++)if(t.test(i))for(uint32_t y=g[3*i+2];y;y&=y-1)U[__builtin_ctz(y)]^=hv[i];
   bool pass=false;
   for(int m=0;m<16;m++){
      Row e=eq;
      bool ok=true;
      for(int i=0;i<4;i++)if(!e.add(hu[i+90],m>>i&1)){ok=false;break;}
      if(!ok)continue;
      for(int j=0;j<30;j++){V z=U[j];
          for(uint32_t y=m;y;y&=y-1)if(g[3*(90+__builtin_ctz(y))+2]>>j&1)z^=hv[90+__builtin_ctz(y)];
          if(!e.add(z,data[j].test(r))){ok=false;break;}
      }
      if(ok){pass=true;break;}
   }
   if(!pass)return r;
 }
 return 0;
}
