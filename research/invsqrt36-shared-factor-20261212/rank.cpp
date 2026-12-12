// Polar rank of each equivalent quadratic, using Gray order over its kernel.
#include <cstdint>
#include <iostream>
#include <cassert>
using namespace std;
int main(){
 unsigned short D[64][16]{},a[16]{},b[16];int n,k;
 while(cin>>n>>k){assert(n<=16&&k<63);
 for(int i=0;i<=k;i++)for(int j=0;j<n;j++)cin>>D[i][j];
 for(int i=0;i<n;i++)a[i]=D[0][i];
 int best=32;uint64_t witness=0;
 for(uint64_t i=0;i<(1ull<<k);i++){
 int r=0;int h=i?1+__builtin_ctzll(i):0;
 for(int j=0;j<n;j++){if(i)a[j]^=D[h][j];b[j]=0;}
 for(int j=0;j<n;j++){
 int z=a[j];
 while(z){int u=__builtin_ctz(z);if(!b[u]){b[u]=z;r++;break;}z^=b[u];}
 if(r>=best)break;
 }
 if(r<best){best=r;witness=i^(i>>1);if(best<=4)break;}
 }
 cout<<best<<" "<<witness<<endl;
 }}
