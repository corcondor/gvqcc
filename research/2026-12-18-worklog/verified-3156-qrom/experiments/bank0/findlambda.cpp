#include<bits/stdc++.h>
using namespace std;
using U=uint32_t;using V=uint64_t;
const int K=12;
int main(){
 int n;U a,d[50],m[50][50];
 cin>>n>>a;
 for(int i=0;i<n;i++)cin>>d[i];for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>m[i][j];
 U delta[1<<K];int code[1<<K];for(int i=1;i<1<<K;i++){
  int j=__builtin_ctz(i);code[i]=j;U g=(i^(i>>1))&~(1<<j);U w=d[j];
  for(;g;g&=g-1)w^=m[j][__builtin_ctz(g)];
  delta[i]=w;
 }
 U D[K]={};
 for(V h=0;h<1ULL<<(n-K);h++){
  V g=(h^(h>>1))<<K;
  if(h){
   int j=__builtin_ctzll(g^(((h-1)^((h-1)>>1))<<K));
   a^=d[j];for(V v=g;v;v&=v-1)a^=m[j][__builtin_ctzll(v)];
   for(int i=0;i<K;i++)D[i]^=m[i][j];
  }
  U r=a;if(!r){cout<<g<<endl;break;}
  bool found=false;
  for(int i=1;i<1<<K;i++){
   r^=D[code[i]]^delta[i];
   if(!r){cout<<(g^(i^(i>>1)))<<endl;found=true;break;}
  }
  if(found){cerr<<"tried "<<(h<<K)<<" sec "<<double(clock())/CLOCKS_PER_SEC<<endl;break;}
 }
}
