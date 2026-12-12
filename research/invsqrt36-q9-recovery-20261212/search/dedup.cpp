#include<bits/stdc++.h>
using namespace std;using U=uint64_t;
map<array<U,6>,int>S;
int main(){
 U g[5],L[7];L[0]=-1;
 for(int i=0;i<6;i++){L[i+1]=0;for(int j=0;j<64;j++)L[i+1]|=U(j>>i&1)<<j;}
 int d;
 while(cin>>d){
 for(auto &a:g)cin>>a;
 U basis[64]={};array<U,6> res={};res[0]=d;
 auto add=[&](U a){
  for(int i=63;i>=0;i--)if(a>>i&1)a^=basis[i];
  if(!a)abort();
  int k=63-__builtin_clzll(a);for(int j=k+1;j<64;j++)if(basis[j]>>k&1)basis[j]^=a;
  basis[k]=a;
 };
 for(auto l:L)add(l);for(auto l:g)add(l);
 int h=1;for(int j=0;j<64;j++)if(basis[j]&&j!=63&&j!=62&&j!=61&&j!=59&&j!=55&&j!=47&&j!=31)res[h++]=basis[j];assert(h==6);
 if(!S[res]++){cout<<d;for(auto a:g)cout<<" "<<a;cout<<endl;}
 }
}
