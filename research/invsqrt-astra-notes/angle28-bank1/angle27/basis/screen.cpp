#include<iostream>
#include<random>
#include<cstdint>
#include<ctime>
#ifdef __AVX512F__
#include<immintrin.h>
#endif
using namespace std;using U=uint64_t;using V=__uint128_t;
inline int low(U w){return __builtin_ctzll(w);}
template<int L> bool singular(U *a,int n){
#ifdef __AVX512F__
 alignas(64) U e[80]={};
 for(int k=0;k<L;k++)_mm512_store_si512(e+k*8,_mm512_load_si512(a+8*k));
 for(int j=0;j<n-2;j++){
   U z=e[j];
   if(!z)return true;
   __m512i w=_mm512_set1_epi64(z), b=_mm512_set1_epi64(z&-z);
   for(int i=0;i<L;i++){
    __m512i y=_mm512_load_si512(e+i*8);
    _mm512_store_si512(e+i*8,_mm512_mask_xor_epi64(y,_mm512_test_epi64_mask(y,b),y,w));
   }
 }
 return false;
#else
 U e[64]={};
 for(int j=0;j<n-2;j++){
  U x=a[j];
  while(x){int k=low(x);if(!e[k]){e[k]=x;break;} x^=e[k];}
  if(!x)return true;
 }
 return false;
#endif
}
int main(){
 ios::sync_with_stdio(false);
 int n;cin>>n;U seed;cin>>seed;
 mt19937_64 random(seed);alignas(64) U T[64][64]={};for(int i=0;i<n;i++)for(int j=0;j<n;j++){U l,h;cin>>l>>h;if(h)return 1;if(j>0)T[i][j-1]=l;}
 U D[64][64];int m;cin>>m;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>D[i][j];
 alignas(64) U a[64]={};U u;
 for(int it=0;it<8000000;it++){
  if(!(it%256)){
   u=(random()&((U(1)<<n)-2))|U(1)<<(n-1);
   fill(a,a+64,0);
   for(U w=u;w;w&=w-1){int i=low(w);for(int j=0;j<64;j++)a[j]^=T[i][j];}
  }else{
   int i=__builtin_ctz(it)+1;u^=U(1)<<i;
   for(int j=0;j<64;j++)a[j]^=T[i][j];
  }
  if(!(n<=42?singular<5>(a,n):n<=50?singular<6>(a,n):singular<8>(a,n)))continue;
  U E[64]={},Y[64]={};
  for(int j=1;j<n-1;j++){
   U x=a[j-1],p=U(1)<<j;
   while(x){
    int i=low(x);if(!E[i]){E[i]=x;Y[i]=p;break;}x^=E[i];p^=Y[i];
   }
   if(!x){
      U c=0;
      for(U q=u;q;q&=q-1)for(U b=p;b;b&=b-1)c^=D[low(q)][low(b)];
      bool ok=true;
      for(int b=0;b<m;b++)if(!((c>>(b*16))&65535)){ok=false;break;}
      if(!ok)break;
      cout<<u<<" 0 "<<p<<" 0 "<<it<<endl;return 0;}
  }
 }
 return 1;
}
