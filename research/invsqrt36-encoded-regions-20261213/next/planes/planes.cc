#include <algorithm>
#include <cstdint>
#include <vector>
#include <iostream>
#include <bit>
#include <random>
#include <omp.h>
using namespace std;
int main(int argc,char**argv){
 int k=atoi(argv[1]),n=1<<k;
 vector<char> S(n);vector<int> X;
 uint32_t x;
 while(cin.read((char*)&x,4)){if(x>=n||S[x])return 1;S[x]=1;X.push_back(x);}
 vector<uint64_t> R(n,0);
 for(int l=0;l<64;l++)for(int v:X)R[(l<<(k-6))|(v>>6)]|=1ULL<<((v^l)&63);
 mt19937 g(20261212);shuffle(X.begin(),X.end(),g);
 int mx=0,ok=0;
 #pragma omp parallel for schedule(dynamic,64) reduction(max:mx) reduction(+:ok)
 for(int d=1;d<n;d++){
  vector<int> T;T.reserve(400);
  int p=0;bool all=true;
  for(int v=0;v<n/64;v++){
   uint64_t z=0;int j=0;
   while(z!=~0ULL){
    if(j==(int)T.size()){
     while(p<X.size()&&!S[X[p]^d])++p;
     if(p==X.size())break;
     int t=X[p++];T.push_back(((t&63)<<(k-6))|(t>>6));
    }
    z|=R[v^T[j++]];
   }
   if(z!=~0ULL){all=false;break;}
  }
  ok+=all;mx=max(mx,(int)T.size());
 }
 cout<<k<<" words "<<X.size()<<" nonzero_directions "<<n-1<<" covered "<<ok<<" max_witnesses "<<mx<<endl;
 return ok!=n-1;
}
