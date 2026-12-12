#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct A {U a[40];A operator^(const A&B)const{A y;for(int i=0;i<40;i++)y.a[i]=a[i]^B.a[i];return y;}int rank()const{U b[40]={};int r=0;for(U x:a){while(x){int j=63-__builtin_clzll(x);if(!b[j]){b[j]=x;r++;break;}x^=b[j];}}return r;}};
int main(){int n;cin>>n;assert(n<=24);vector<A> L(n);A z;for(auto &w:z.a)cin>>w;for(auto &x:L)for(auto &w:x.a)cin>>w;int m=42,y=0;for(int i=0;i<(1<<n);i++){if(i)z=z^L[__builtin_ctz(i)];int q=z.rank();if(q<m)m=q,y=i^(i>>1);}cout<<(m/2)<<" "<<y<<endl;}
