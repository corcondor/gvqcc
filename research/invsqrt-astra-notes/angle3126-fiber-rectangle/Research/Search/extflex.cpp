#include<bits/stdc++.h>
using namespace std;using U=uint64_t;
int main(){
 int n,m;while(cin>>n>>m){
 U V[55][55],H[55][55],P[55][55],D[40],A[55],C[55],R[55];
 for(int i=0;i<m;i++)cin>>D[i];
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>V[i][j]>>H[i][j]>>P[i][j];
 mt19937_64 ran(177);
 bool solved=false;
 for(int iter=0;iter<40000000&&!solved;iter++){
  static U u;
  if(!(iter&1023)){
   u=(ran()&((1ull<<n)-1))|(1ull<<(n-1));memset(A,0,sizeof(A));memset(C,0,sizeof(C));memset(R,0,sizeof(R));
   for(U t=u;t;t&=t-1){int x=__builtin_ctzll(t);for(int i=0;i<n;i++){A[i]^=V[x][i];C[i]^=H[x][i];R[i]^=P[x][i];}}
  }else{int x=__builtin_ctz(iter);u^=1ull<<x;for(int i=0;i<n;i++){A[i]^=V[x][i];C[i]^=H[x][i];R[i]^=P[x][i];}}
  U B[64]={},T[64]={};
  for(int i=0;i<n;i++){
   U t=A[i],h=1ull<<i;
   while(t){int j=__builtin_ctzll(t);if(!B[j]){B[j]=t;T[j]=h;break;}t^=B[j];h^=T[j];}
   if(!t){U z=0,fc=0;for(U a=h;a;a&=a-1){z^=C[__builtin_ctzll(a)];fc^=R[__builtin_ctzll(a)];}
    if(!z)continue;bool ok=true;for(int j=0;j<m;j++)if(!(D[j]&~fc)){ok=false;break;}
    if(ok){cout<<u<<" "<<h<<" "<<iter<<" "<<fc<<endl;solved=true;break;}
   }
  }
 }
 if(!solved)cout<<0<<" "<<0<<" "<<0<<" "<<0<<endl;
 }
}
