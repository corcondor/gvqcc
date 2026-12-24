// Enumerate planes of a 23-dimensional high prefix modulo 1.
// An independent pair is represented by its unique binary row echelon basis.
// The 25 + 23 bits of a projected product are, in order, membership in
// H and coordinates of H/(U+Q). Row labels carry a 24th correction bit.
#include <cstdint>
#include <cstdio>
#include <cassert>
using U=unsigned long long;
using W=unsigned;
constexpr int N=22;
U mat[N][N],active[76][256];
W state[76],count[76];
int main(){
 for(auto &row:mat)for(auto &v:row) assert(scanf("%llu",&v)==1);
 for(int i=0;i<76;++i){
   assert(scanf("%u%u",state+i,count+i)==2);
   assert(count[i] && count[i]<=256);
   for(unsigned j=0;j<count[i];++j)assert(scanf("%llu",active[i]+j)==1);
 }
 U planes=0,extensions=0,success=0,kernels=0;
 #pragma omp parallel for reduction(+:planes,extensions,success,kernels) schedule(dynamic,1024)
 for(W a=1;a<(1u<<N);++a){
   int pivot=__builtin_ctz(a);
   // To obtain a canonical second basis, restrict b to coordinates
   // above the pivot, then require a to vanish at b's pivot.
   U basis[25]={},proj[N]={};
   W labels[25],kernel[N],n=0;
   for(W r=a;r;r&=r-1){
     int i=__builtin_ctz(r);
     for(int j=pivot+1;j<N;++j)proj[j]^=mat[i][j];
   }
   for(int j=pivot+1;j<N;++j){
     U h=proj[j]; W b=1u<<j;
     while(h&0x1ffffff){
       int i=__builtin_ctzll(h);
       if(!basis[i]){basis[i]=h;labels[i]=b;break;}
       h^=basis[i];b^=labels[i];
     }
     if(!(h&0x1ffffff))kernel[n++]=b;
   }
   W b=0;
   for(W c=1;c<(1u<<n);++c){
     b^=kernel[__builtin_ctz(c)];
     if(a&(b&-b))continue;
     ++planes;
     U h=0;
     for(W r=b;r;r&=r-1)h^=proj[__builtin_ctz(r)];
     assert(!(h&0x1ffffff));
     U mask=h>>25;
     // An H product in U+Q is not an obstruction to this relaxed test.
     if(!mask)++kernels;
     for(unsigned f=0;f<16;++f){
       W S=((f&1)?a:0)^((f&2)?b:0);
       W toggle=(f>>2)&1;
       U q=mask|((U)(f>>3)<<23);
       bool ok=true;
       for(int i=0;i<76;++i){
         W val=toggle^__builtin_parity(state[i]&S),j=0;
         while(j<count[i] && __builtin_parityll(active[i][j]&q)!=val)++j;
         if(j==count[i]){ok=false;break;}
       }
       if(ok){
         ++success;
         if(mask)++extensions;
         printf("hit %u %u %u %llu\n",a,b,f,mask);
       }
     }
   }
 }
 printf("%llu %llu %llu %llu\n",planes,kernels,success,extensions);
}
