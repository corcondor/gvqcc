#include <cstdint>
#include <cstdlib>
#include <vector>
#include <algorithm>
using namespace std;
// Exact differences on a chosen coordinate space, in decreasing fiber size.
extern "C" uint64_t scan(int n, uint64_t *a, int k, uint8_t *ok, uint64_t stop, uint64_t limit) {
 uint64_t cnt=0,S=(1ULL<<k),mask=S-1,h=S-1;ok[0]=1;
 sort(a,a+n);
 vector<pair<int,int>> ranges;
 for(int i=0,j;i<n;i=j){
  j=i+1;
  while(j<n && ((a[i]^a[j])>>k)==0)++j;
  if(j>i+1)ranges.push_back({j-i,i});
 }
 sort(ranges.rbegin(),ranges.rend());
 for(auto [c,l]:ranges){
  for(int i=l;i<l+c;i++){
   uint64_t x=a[i]&mask;
   for(int j=l;j<i;j++){
    auto d=x^(a[j]&mask);
    h-=!ok[d];ok[d]=1;
   }
   cnt+=i-l;
   if(cnt>=limit||h<=stop)return cnt;
  }
 }
 return cnt;
}
