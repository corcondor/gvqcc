#include <immintrin.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>
#include <iostream>
using namespace std;
int main(){
 int n,cut; uint64_t mask;
 while(cin>>cut>>n>>mask){
  cin.get();
  vector<uint64_t> vv(n);
  cin.read((char*)vv.data(),8*n);
  uint64_t M=0;
  for(auto v:vv)M|=v;
  M&=mask;
  int r=__builtin_popcountll(M);
  for(int k=3;k<=6;k++){
   uint64_t m=(1ULL<<k)-1;int ct=0,ok=0,lim=1<<(k-1),mx=0;
   vector<pair<uint64_t,int>> wins;
   while(m<1ULL<<r){
    uint64_t sub=_pdep_u64(m,M);
    uint64_t seen=0;
    int j=0;
    for(auto v:vv){
     seen|=1ULL<<_pext_u64(v,sub);
     j++;
     if((j&15)==0 && __builtin_popcountll(seen)>lim)break;
    }
    if(__builtin_popcountll(seen)<=lim){
     ok++;
     if(wins.size()<10)wins.emplace_back(sub,__builtin_popcountll(seen));
    }
    mx=max(mx,j);
    ct++;
    uint64_t a=m&-m,b=m+a;
    m=b|(((b^m)>>2)/a);
   }
   cout<<cut<<" "<<k<<" "<<ct<<" "<<ok<<" "<<mx;
   for(auto [m,v]:wins){cout<<" "<<m<<":"<<v;}
   cout<<endl;
  }
 }
}
