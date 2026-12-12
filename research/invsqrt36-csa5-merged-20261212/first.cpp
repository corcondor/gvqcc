#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <algorithm>
using namespace std;
using V=array<uint64_t,4>;
V add(V a,V b){for(int k=0;k<4;k++)a[k]^=b[k];return a;}
int pivot(const V&a){for(int k=0;k<4;k++)if(a[k])return k*64+__builtin_ctzll(a[k]);return -1;}
int main(){
 int n;if(!(cin>>n)||n<1||n>30)return 1;
 vector<vector<V>> P(n,vector<V>(n)),Z=P;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){for(auto &x:P[i][j])cin>>x;for(auto &x:Z[i][j])cin>>x;}
 vector<V> p(n),z(n);
 vector<V> basisP(256),basisZ(256); vector<uint32_t> ids(256),stamp(256);
 for(uint32_t step=1;step<(1u<<n);step++){
  int k=__builtin_ctz(step);
  for(int j=0;j<n;j++){p[j]=add(p[j],P[k][j]);z[j]=add(z[j],Z[k][j]);}
  for(int j=0;j<n;j++){
   V x=p[j], y=z[j];uint32_t b=1u<<j;
   for(;;){
    int t=pivot(x);if(t<0){if(pivot(y)>=0){cout<<(step^(step>>1))<<" "<<b<<" "<<step<<"\n";return 0;}break;}
    if(stamp[t]!=step){stamp[t]=step;basisP[t]=x;basisZ[t]=y;ids[t]=b;break;}
    x=add(x,basisP[t]);y=add(y,basisZ[t]);b^=ids[t];
   }
  }
 }
 cout<<"0 0 "<<((1u<<n)-1)<<"\n";
}
