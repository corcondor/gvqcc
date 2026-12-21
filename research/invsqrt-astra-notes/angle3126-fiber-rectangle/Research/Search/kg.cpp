#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;using V=__uint128_t;
int ct(V x){return U(x)?__builtin_ctzll(x):64+__builtin_ctzll(U(x>>64));}
int main(int argc,char**argv){
 int n;cin>>n;U T[56][56];V W[56],Y[77]={};for(int i=0;i<n;i++){
  U l,h;cin>>l>>h;V w=W[i]=l|(V(h)<<64);while(w){int p=ct(w);if(!Y[p]){Y[p]=w;break;}w^=Y[p];}for(int j=0;j<n;j++)cin>>T[i][j];}
 U a[56]={};
 U nlim=argc>1?strtoull(argv[1],nullptr,10):3000000;
 for(U j=1;j<min(1ul<<(n-2),nlim+1);j++){
  int i=2+__builtin_ctzll(j);for(int b=1;b<n;b++)a[b]^=T[i][b];
  U u=(j^(j>>1))<<2;int low=__builtin_ctzll(u);U A[64]={};
  bool full=true;
  for(int h=1;h<n;h++){
   if(h==low)continue;
   U z=a[h];
   while(z&&A[__builtin_ctzll(z)])z^=A[__builtin_ctzll(z)];
   if(!z){full=false;break;}
   A[__builtin_ctzll(z)]=z;
  }
  if(full)continue;
  memset(A,0,sizeof(A));U B[64]={};
  for(int h=1;h<n;h++){
   if(h==low)continue;
   U z=a[h],s=1ul<<h;
   while(z){int p=__builtin_ctzll(z);if(!A[p]){A[p]=z;B[p]=s;break;}z^=A[p];s^=B[p];}
   if(!z){
    V g=0,f=0;for(U r=s;r;r&=r-1)g^=W[__builtin_ctzll(r)];
    for(U r=u;r;r&=r-1)f^=W[__builtin_ctzll(r)];
    V w=f&g;while(w){int p=ct(w);if(!Y[p]){cout<<u<<" "<<s<<endl;return 0;}w^=Y[p];}
   }
  }
 }
}
