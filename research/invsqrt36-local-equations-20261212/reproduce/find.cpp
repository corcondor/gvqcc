#include<bits/stdc++.h>
using namespace std;
using U=__uint128_t;
U F,M[128],W[256];
U read(){uint64_t x,y;cin>>x>>y;return U(x)<<64|y;}
int hi(U x){return x>>64?127-__builtin_clzll(x>>64):63-__builtin_clzll(x);}
bool reducible(U v){while(v){int j=hi(v);if(!M[j])return false;v^=M[j];}return true;}
U P[11000]; int a[11000],b[11000];
int main(){
 F=read();for(int i=0;i<68;i++){U z=read();M[hi(z)]=z;}
 for(int i=0;i<256;i++)W[i]=read();
 int m=0;for(int i=1;i<256;i++)for(int j=i+1;j<256;j++)if(j<(i^j))P[m]=W[i]&W[j],a[m]=i,b[m++]=j;
 for(int i=0;i<m;i++)for(int j=0;j<i;j++)if(reducible(F^(P[i]&P[j])))cout<<a[i]<<' '<<b[i]<<' '<<a[j]<<' '<<b[j]<<'\n';
}
