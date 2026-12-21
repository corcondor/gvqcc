#include<bits/stdc++.h>
using namespace std;using U=uint64_t;
int main(){
 int n,m;while(cin>>n>>m){
 U V[55][55],H[55][55],A[55],C[55];for(int i=0;i<n;i++)for(int j=0;j<m;j++)cin>>V[i][j]>>H[i][j];
 mt19937_64 ran(17324);bool solved=false;
 for(int iter=0;iter<1000000;iter++){
  U u=ran()&((1ull<<n)-1);memset(A,0,sizeof(A));memset(C,0,sizeof(C));
  for(U t=u;t;t&=t-1){int x=__builtin_ctzll(t);for(int i=0;i<m;i++){A[i]^=V[x][i];C[i]^=H[x][i];}}
  U B[64]={},T[64]={};
  for(int i=0;i<m;i++){
   U t=A[i],h=1ull<<i;
   while(t){int j=__builtin_ctzll(t);if(!B[j]){B[j]=t;T[j]=h;break;}t^=B[j];h^=T[j];}
   if(!t){U z=0;for(U a=h;a;a&=a-1)z^=C[__builtin_ctzll(a)];
    if(z){cout<<u<<" "<<h<<" "<<iter<<endl;solved=true;break;}
   }
  }
  if(solved)break;
 }
 if(!solved)cout<<0<<" "<<0<<" "<<0<<endl;
 }
}
