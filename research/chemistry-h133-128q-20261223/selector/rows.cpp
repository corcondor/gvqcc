#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
int main(){
 ios::sync_with_stdio(false); cin.tie(0);
 uint32_t n,k;
 while(cin>>n>>k){
  uint32_t c[32][32]={};
  for(int i=0;i<n;++i)for(int j=0;j<i;++j){cin>>c[i][j];c[j][i]=c[i][j];}
  int m=n < 10 ? n : 10, o=n-m; vector<uint32_t> cross[32];
  for(int i=n-1;i>=m;--i){
    cross[i].resize(1<<m);
    for(int j=1;j<1<<m;++j)cross[i][j]=cross[i][j&(j-1)]^c[i][__builtin_ctz(j)];
  }
  while(k--){
    uint32_t b[32]={};
    uint32_t F[1<<10];
    cin>>F[0];for(int i=0;i<n;++i)cin>>b[i];
    for(int i=0;i<m;++i)for(int j=0;j<1<<i;++j){
      uint32_t x=F[j]^b[i];for(int t=j;t;t&=t-1)x^=c[i][__builtin_ctz(t)];
      F[(1<<i)+j]=x;
    }
    uint32_t z=0, h=0, first=0;
    for(uint32_t u=0;u<1u<<o;++u){
     if(u){
       int i=m+__builtin_ctz(u);
       uint32_t v=b[i]; for(int t=z;t;t&=t-1)v^=c[i][m+__builtin_ctz(t)];
       z ^=1u<<(i-m);
       for(int j=0;j<1<<m;++j)F[j]^=v^cross[i][j];
     }
     uint32_t hh=0;for(int j=0;j<1<<m;++j)hh+=F[j]==0;
     if(hh&&!h)for(int j=0;j<1<<m;++j)if(!F[j]){first=(z<<m)|j;break;}
     h+=hh;
    }
    cout<<h<<" "<<first<<"\n";
  }
  cout.flush();
 }
}
