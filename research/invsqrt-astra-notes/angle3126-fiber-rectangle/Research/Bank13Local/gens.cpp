#include<bits/stdc++.h>
using namespace std;using U=uint32_t;using V=uint64_t;
int main(){
 int n,m;cin>>n>>m;V T[32][32];for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>T[i][j];
 V a[32]={};int total=0;
 for(int j=1;j<(1<<(n-1));j++){
  int i=1+__builtin_ctz(j);for(int b=0;b<n;b++)a[b]^=T[i][b];
  U u=(j^(j>>1))<<1;int low=__builtin_ctz(u);
  V A[64]={};U B[64]={};
  for(int h=low+1;h<n;h++){
   V z=a[h];U s=1u<<h;
   while(z){int p=__builtin_ctzll(z);if(!A[p]){A[p]=z;B[p]=s;break;}z^=A[p];s^=B[p];}
   if(!z){cout<<u<<" "<<s<<"\n";if(++total==m)return 0;}
  }
 }
 cerr<<total<<" time "<<clock()/1.e6<<endl;
}
