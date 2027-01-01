// Quotient by arbitrary separable controls, two pilot products times
// separable controls, and their cross term. A lost rank is necessary.
#include <cstdint>
#include <iostream>
#include <cassert>
#include <array>
#include <algorithm>
using namespace std;
using V=array<uint64_t,16>;
V B[1024],T[128],H[88];
bool used[1024];
bool add(V v){
 for(int i=0;i<16;i++){
  while(v[i]){
   int p=64*i+__builtin_ctzll(v[i]);
   if(!used[p]){used[p]=1;B[p]=v;return true;}
   for(int j=i;j<16;j++)v[j]^=B[p][j];
  }
 }
 return false;
}
V operator&(V a,const V& b){for(int j=0;j<16;j++)a[j]&=b[j];return a;}
int main(){
 int n;cin>>n;assert(0<n&&n<=128);
 for(int i=0;i<n;i++)for(auto& x:T[i])cin>>x;
 assert(cin);
 for(int i=0;i<988;i++){
  H[i/13][i/64]|=uint64_t(1)<<(i%64);
  if(i%13)H[75+i%13][i/64]|=uint64_t(1)<<(i%64);
 }
 int count=0,hit=0,best=0;
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
  count++;fill(used,used+1024,false);
  for(auto& h:H){add(h);add(T[i]&h);add(T[j]&h);}
  add(T[i]&T[j]);
  int drop=0;for(int k=0;k<n;k++)if(k!=i&&k!=j&&!add(T[k]))drop++;
  if(drop){hit++;best=max(best,drop);if(hit<5)cerr<<i<<" "<<j<<" "<<drop<<endl;}
 }
 cout<<n<<" "<<count<<" "<<hit<<" "<<best<<endl;
}
