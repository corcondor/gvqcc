#include <vector>
#include <cstdint>
#include <algorithm>
using namespace std;
// packed (L, seven quiet bits, sixteen other bits)
extern "C" uint64_t add_coset(int n,uint64_t* t,int* ds,int m,uint8_t* present){
 vector<vector<uint16_t>> buckets(1<<17);
 for(int i=0;i<n;i++)buckets[t[i]>>16].push_back((uint16_t)t[i]);
 uint64_t ct=0;
 for(int i=0;i<m;i++){
  int d=ds[i];
  auto ok=present+65536*i;
  int un=65536;
  vector<pair<uint64_t,int>> ranks;
  for(int j=0;j<(1<<17);++j)if(j<=(j^d)&&!buckets[j].empty()&&!buckets[j^d].empty())
     ranks.push_back({buckets[j].size()*buckets[j^d].size(),j});
  sort(ranks.rbegin(),ranks.rend());
  uint64_t tries=0;
  for(auto [s,j]:ranks){
    for(int x:buckets[j]){
      for(int y:buckets[j^d]){un-=!ok[x^y];ok[x^y]=1;}
      tries+=buckets[j^d].size();
      if(!un||tries>=50000000)break;
    }
    if(!un||tries>=50000000)break;
  }
  ct+=tries;
 }
 return ct;
}
