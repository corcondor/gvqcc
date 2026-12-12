#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
int main(){
 int n,d;if(!(cin>>n>>d)||n<1||n>31||d<0||d>24)return 1;
 vector<uint32_t> a(n);for(auto &v:a)cin>>v;
 vector<vector<uint32_t>> h(d,vector<uint32_t>(n));
 for(auto &r:h)for(auto &v:r)cin>>v;
 vector<uint32_t> answer; vector<uint64_t> hist(n+1);int best=n+1;
 for(int i=0;i<(1<<d);i++){
  if(i){const int b=__builtin_ctz(i);for(int j=0;j<n;j++)a[j]^=h[b][j];}
  array<uint32_t,32> piv{};int rank=0;
  for(auto r:a)while(r){
   const int p=__builtin_ctz(r);
   if(piv[p])r^=piv[p];else {piv[p]=r;rank++;break;}
  }
  hist[rank]++;if(rank<best){best=rank;answer=a;}
 }
 for(auto x:hist)cout<<x<<' ';cout<<'\n';
 for(auto x:answer)cout<<x<<' ';cout<<'\n';
}

