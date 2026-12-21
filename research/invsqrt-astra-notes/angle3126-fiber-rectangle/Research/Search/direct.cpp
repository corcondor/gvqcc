#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using V=__uint128_t;
int main(){
 int n;cin>>n;U T[56][56]={};V W[56],Y[77]={};for(int i=0;i<n;i++){
  U l,h;cin>>l>>h;V w=W[i]=l|(V(h)<<64);while(w){int p=U(w)?__builtin_ctzll(U(w)):64+__builtin_ctzll(U(w>>64));if(!Y[p]){Y[p]=w;break;}w^=Y[p];}
  for(int j=0;j<n;j++)cin>>T[i][j];}
 U a[56]={};V f=W[n-1];
 for(int b=0;b<n;b++)a[b]=T[n-1][b];
 for(U j=0;j<min(1ul<<(n-2),26000000ul);j++){
  if(j){int i=1+__builtin_ctzll(j);for(int b=0;b<n;b++)a[b]^=T[i][b];f^=W[i];}
  U u=((j^(j>>1))<<1)|(1ul<<(n-1));
  U A[64]={};U B[64]={};
  for(int h=1;h<n-1;h++){
   U z=a[h];U s=1ul<<h;
   while(z){int p=__builtin_ctzll(z);if(!A[p]){A[p]=z;B[p]=s;break;}z^=A[p];s^=B[p];}
   if(!z){
    V g=0;for(U r=s;r;r&=r-1)g^=W[__builtin_ctzll(r)];
    V w=f&g;while(w){int p=U(w)?__builtin_ctzll(U(w)):64+__builtin_ctzll(U(w>>64));if(!Y[p]){cout<<u<<" "<<s<<endl;return 0;}w^=Y[p];}
   }
  }
 }
}
