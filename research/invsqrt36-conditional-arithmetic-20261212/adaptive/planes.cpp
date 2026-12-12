// Necessary fourth-degree condition on a chosen set of care rows.
#include <cassert>
#include <iostream>
#include <algorithm>
using namespace std;
using U=__uint128_t;
U tensor4[10][10][10][10];
U read_mask(){
 unsigned long long x,y;
 if (!(cin>>x>>y)) abort();
 return (U(x)<<64)^y;
}
#define EACH(i,m) for(int _##i=(m),i;_##i&&((i=__builtin_ctz(_##i)),true);_##i&=_##i-1)
int hb(int m){return 1<<(31-__builtin_clz(m));}
int main(){
 int n;
 while(cin>>n){
  assert(n==9||n==10);
  int N=1<<n,hit=0,tot=0;
  U signal=read_mask();
  assert(signal);
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++)for(int l=k+1;l<n;l++){
   U y=read_mask();
   int p[]={i,j,k,l};
   do{tensor4[p[0]][p[1]][p[2]][p[3]]=y;}while(next_permutation(p,p+4));
  }
  // The highest set bit is the pivot. Previous pivots must be absent.
  for(int u=1;u<N/8;u++)
   for(int v=hb(u)*2;v<N/4;v++)if(!(v&hb(u)))
    for(int h=hb(v)*2;h<N/2;h++)if(!(h&(hb(u)|hb(v)))){
     U z[10]={};
     EACH(i,u)EACH(j,v)EACH(l,h)for(int a=0;a<n;a++)z[a]^=tensor4[i][j][l][a];
     int m=hb(u)|hb(v)|hb(h);
     for(int k=hb(h)*2;k<N;k++)if(!(k&m)){
      tot++;U r=signal;
      EACH(a,k)r^=z[a];
      if(!r){hit++;cout<<u<<" "<<v<<" "<<h<<" "<<k<<" ";};
     }
    }
  assert(tot==(n==9?3309747:53743987));
  cout<<tot<<" "<<hit<<endl;
 }
}
