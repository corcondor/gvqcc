#include<iostream>
#include<random>
#include<cstdint>
using namespace std; using U=uint64_t;using V=__uint128_t;
int low(V x){return U(x)?__builtin_ctzll(U(x)):64+__builtin_ctzll(U(x>>64));}
int main(){
 ios::sync_with_stdio(false);
 int n,m,d,w;U seed;cin>>n>>m>>d>>w>>seed;
 if(d*m+w>128||m*(n-2)>128||n>60)return 2;
 V tab[60][60];for(int j=0;j<n;j++)for(int k=0;k<n;k++){U l,h;cin>>l>>h;tab[j][k]=V(l)|(V(h)<<64);}
 mt19937_64 rd(seed); V mask=(V(1)<<d)-1;
 for(int t=0;t<50000000;t++){
  V E[128]={},F[128]={};U A[8]={};V mat[60]={};
  for(int b=0;b<m;b++){
   U a=(rd()&((U(1)<<n)-2))|(U(1)<<(n-1));A[b]=a;
   fill(mat,mat+n,0);
   for(U x=a;x;x&=x-1){
    int j=low(x);
    for(int k=1;k<n-1;k++)mat[k]^=tab[j][k];
   }
   for(int k=1;k<n-1;k++){
    V z=(mat[k]>>d)|((mat[k]&mask)<<(w+b*d));
    V y=V(1)<<(b*(n-2)+k-1);
    while(z){
     int j=low(z);
     if(!E[j]){E[j]=z;F[j]=y;break;}
     z^=E[j];y^=F[j];
    }
    if(z||b!=m-1)continue;
    bool ok=true;U B[8]={};
    for(int i=0;i<m;i++){
     B[i]=U(y>>(i*(n-2)))&((U(1)<<(n-2))-1);
     if(!B[i])ok=false;
    }
    if(!ok)continue;
    cout<<t;
    for(int i=0;i<m;i++)cout<<" "<<A[i]<<" "<<(B[i]<<1);
    cout<<endl;return 0;
   }
  }
 }
 return 1;
}
