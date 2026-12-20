#include<iostream>
#include<random>
#include<cstdint>
#include<ctime>
using namespace std;using U=uint64_t;using V=__uint128_t;
int low(V w){return U(w)?__builtin_ctzll(w):64+__builtin_ctzll(w>>64);}
int main(){
 ios::sync_with_stdio(false);
 int n;cin>>n;U seed;cin>>seed;
 mt19937_64 random(seed);V T[100][100];for(int i=0;i<n;i++)for(int j=0;j<n;j++){U l,h;cin>>l>>h;T[i][j]=V(l)|V(h)<<64;}
 V a[100]={};V u;
 for(int it=0;it<150000000;it++){
  if(!(it%256)){
   u=((V(random())|(V(random())<<64))&((V(1)<<n)-2))|V(1)<<(n-1);
   fill(a,a+n,0);
   for(V w=u;w;w&=w-1){int i=low(w);for(int j=0;j<n;j++)a[j]^=T[i][j];}
  }else{
   int i=__builtin_ctz(it)+1;u^=V(1)<<i;
   for(int j=0;j<n;j++)a[j]^=T[i][j];
  }
  V E[80]={},Y[80]={};
  for(int j=1;j<n-1;j++){
   V x=a[j],p=V(1)<<j;
   while(x){
    int i=low(x);if(!E[i]){E[i]=x;Y[i]=p;break;}x^=E[i];p^=Y[i];
   }
   if(!x){cout<<U(u)<<" "<<U(u>>64)<<" "<<U(p)<<" "<<U(p>>64)<<" "<<it<<endl;return 0;}
  }
 }
 return 1;
}
