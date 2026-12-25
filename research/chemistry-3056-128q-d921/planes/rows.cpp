#include <immintrin.h>
#include <stdint.h>
#include <cstdio>
#include <vector>
#include <algorithm>
using namespace std;
using U=unsigned long long;
using V=__m512i;
int n,r,t,q,h;
struct C {U fixed;int idx[4];V v;};
C f[320];
int dot[32][193],dl[32];
V x[200],F[4][64];U p[9][8];
V all=_mm512_set1_epi64(-1);
inline V eval(const C &f,int a){
 V z=f.v;
 if(a>0)z^=F[0][f.idx[0]];
 if(a>1)z^=F[1][f.idx[1]];
 if(a>2)z^=F[2][f.idx[2]];
 if(a>3)z^=F[3][f.idx[3]];
 return z;
}
int main(){
 if(scanf("%d%d%d%d%d",&n,&r,&t,&q,&h)!=5)return 2;
 if(n+r+t>192||r>24||n<9)return 3;
 for(int i=0;i<9;i++){
  for(int j=0;j<512;j++)if((j>>i)&1)p[i][j>>6]|=1ULL<<(j&63);
  x[i]=_mm512_loadu_si512(p[i]);
 }
 for(int i=0;i<2*(r+t);i++){
  U a;scanf("%llu",&a);
  f[i].fixed=a&((1ULL<<n)-1);
  for(int j=0;j<4;j++)f[i].idx[j]=(a>>(n+6*j))&63;
 }
 for(int i=0;i<q;i++){
  for(int j=0;j<3;j++){
   U a;scanf("%llu",&a);
   while(a){dot[i][dl[i]++]=64*j+__builtin_ctzll(a);a&=a-1;}
  }
 }
 for(int j=0;j<4;j++)F[j][0]=_mm512_setzero_si512();
 vector<int> swaps[40];
 for(int i=0;i<2*(r+t);i++)for(int j=9;j<n;++j)if((f[i].fixed>>j)&1)swaps[j].push_back(i);
 for(int row=0;row<h;row++){
  int y,b;scanf("%d%d",&y,&b);
  for(int i=0;i<2*(r+t);i++){
   int u;scanf("%d",&u);f[i].v=u?all:_mm512_setzero_si512();
   for(int j=0;j<9;++j)if((f[i].fixed>>j)&1)f[i].v^=x[j];
  }
  for(int j=9;j<n;j++)x[j]=_mm512_setzero_si512();
  vector<U> out;
  for(U a=0;a<(1ULL<<(n-9));a++){
   if(a){int j=9+__builtin_ctzll(a);x[j]^=all;for(int i:swaps[j])f[i].v^=all;}
   for(int i=0;i<r;++i){
    int c=i/6,k=1<<(i%6);
    V z=eval(f[2*i],c+1)&eval(f[2*i+1],c+1);x[n+i]=z;
    for(int j=0;j<k;++j)F[c][k+j]=F[c][j]^z;
   }
   for(int i=r;i<t+r;++i)x[n+i]=eval(f[2*i],4)&eval(f[2*i+1],4);
   V ok=all;
   for(int i=0;i<q;i++){
    V z=((b>>i)&1)?_mm512_setzero_si512():all;
    for(int j=0;j<dl[i];++j)z^=x[dot[i][j]];
    ok&=z;
    if(i>=7&&!_mm512_test_epi64_mask(ok,ok))break;
   }
   if(_mm512_test_epi64_mask(ok,ok)){
    U bits[8];_mm512_storeu_si512(bits,ok);
    for(int i=0;i<8;i++)while(bits[i]){out.push_back(((a^(a>>1))<<9)|(64*i+__builtin_ctzll(bits[i])));bits[i]&=bits[i]-1;}
   }
  }
  printf("%d %zu",y,out.size());for(auto z:out)printf(" %llu",z);puts("");fflush(stdout);
 }
}
