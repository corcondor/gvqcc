#include <immintrin.h>
#include <bits/stdc++.h>
using namespace std;
using Z=__uint128_t;
using L=unsigned long long;
int main(int argc,char**argv){
 int n, k, cap; cin>>n>>k>>cap;
 Z v[188]; for(auto &a:v){L x,y;cin>>x>>y;a=Z(y)<<64|x;}
 int g[94];iota(g,g+94,0);mt19937_64 rand(199);
 for(int epoch=1;epoch<=20000000;epoch++){
  shuffle(g,g+94,rand); Z b[128]={},h[128],dep[18];int d=0;
  for(int i=0;i<2*k;i++){
   Z a=v[g[i/2]*2+i%2],t=Z(1)<<i;
   while(a){
    int j=(L)a?__builtin_ctzll((L)a):64+__builtin_ctzll((L)(a>>64));
    if(!b[j]){b[j]=a;h[j]=t;break;}
    a^=b[j];t^=h[j];
   }
   if(!a && d<8)dep[d++]=t;
  }
  L a[256];Z y[256]={}; int idx[256],m=0;
  for(int i=1;i<1<<d;i++){
    Z q=y[i]=y[i&(i-1)]^dep[__builtin_ctz(i)];q|=q>>1;
    a[i]=_pext_u64((L)q,0x5555555555555555ULL)|(_pext_u64((L)(q>>64),0x5555555555555555ULL)<<32);
    if(__builtin_popcountll(a[i])<=cap)idx[m++]=i;
  }
  for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){
   L u=a[idx[i]]|a[idx[j]];
   if(__builtin_popcountll(u)>cap)continue;
   for(int r=j+1;r<m;r++){
    if(idx[r]==(idx[i]^idx[j]))continue;
    L w=u|a[idx[r]];
    if(__builtin_popcountll(w)>cap)continue;
    cerr<<"ISD "<<epoch<<" size "<<__builtin_popcountll(w)<<"\n";
    for(int t=0;t<k;t++)if(w>>t&1)cout<<g[t]<<" ";
    cout<<"\n";if(!--n)return 0;
    goto next;
   }
  }
 next:;
 }
 return 1;
}
