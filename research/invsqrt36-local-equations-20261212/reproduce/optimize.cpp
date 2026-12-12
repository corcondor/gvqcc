#include <bits/stdc++.h>
using namespace std;
using U=unsigned long long;
using L=array<U,10>;
U tabs[4][256];
void init(){
 int k=0;
 for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){
 U mask= (1ULL<<(8*i+j)) ^ (1ULL<<(8*j+i));for(int x=0;x<256;x++)if((x>>(k%8))&1)tabs[k/8][x]^=mask;k++;
 }
}
int rank2(U x){
 U m=tabs[0][x&255]^tabs[1][x>>8&255]^tabs[2][x>>16&255]^tabs[3][x>>24&255];
 int a=0;
 while(m){
 int k=__builtin_ctzll(m);int i=k/8,j=k%8;
 U wi=m>>(i*8)&255,wj=m>>(j*8)&255;
 constexpr U lsb=0x101010101010101ULL;
 m^=(((m>>j)&lsb)*wi)^(((m>>i)&lsb)*wj);a++;
 }
 return a;
}
int cost(U x,int j){return rank2(x>>9)+int(j!=0&&x>1);}
int main(){
 init();int idx,n,d,best=1000;mt19937_64 rng(135709);double P[64];while(cin>>idx>>n>>d){
 vector<L>K(d);L X{};for(int i=0;i<n;i++)cin>>X[i];for(auto &v:K)for(int i=0;i<n;i++)cin>>v[i];
 for(int repeat=0;repeat<(n==7?70:5);repeat++){
  L x=X,sc{};if(repeat)for(auto v:K)if(rng()&1)for(int i=0;i<n;i++)x[i]^=v[i];
  int s=n-1;for(int i=0;i<n;i++){sc[i]=cost(x[i],i);s+=sc[i];}
  for(int it=0;it<3200;it++){
   if(it%32==0){double temp=0.93*(1.-it/3200.)+.05;for(int l=0;l<52;l++)P[l]=exp(-l/temp);}
   L v=K[rng()%d];int ct=rng()%5;while(ct>=3){auto &p=K[rng()%d];for(int i=0;i<n;i++)v[i]^=p[i];ct-=1;}
   L ns=sc;int t=s;for(int i=0;i<n;i++)if(v[i]){ns[i]=cost(v[i]^x[i],i);t+=int(ns[i])-int(sc[i]);}
   if(t<=s||ldexp((double)rng(),-64)<P[t-s]){
    for(int i=0;i<n;i++)x[i]^=v[i];
    s=t;sc=ns;
    if(s<best){best=s;cout<<best<<" "<<idx;for(int i=0;i<n;i++)cout<<" "<<x[i];cout<<endl;}
   }
  }
 }
 }
}
