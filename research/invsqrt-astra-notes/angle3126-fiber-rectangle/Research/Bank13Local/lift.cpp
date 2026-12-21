#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using R=uint32_t;
int main(){
 int n;
 while(cin>>n){
  U T[32][32],A[32]{},M[32][32],C[32]{};
  for(int i=0;i<n-1;i++)for(int j=0;j<n;j++)cin>>T[i][j]>>M[i][j];
  R m;cin>>m;
  vector<vector<U>> Q(m);
  for(auto &q:Q){int i;cin>>i;q.resize(i);for(U&u:q)cin>>u;}
  int zc=0;
  for(R j=1;j<(1u<<(n-2));j++){
   int i=1+__builtin_ctz(j);for(int b=0;b<n;b++)A[b]^=T[i][b],C[b]^=M[i][b];
   R u=(j^(j>>1))<<1;
   U B[64]{}; R D[64]{};
   int low=__builtin_ctz(u);
   for(int h=1;h<n-1;h++)if(h!=low){
    U z=A[h];R s=1u<<h;
    while(z){int p=__builtin_ctzll(z);if(!B[p]){B[p]=z;D[p]=s;break;}z^=B[p];s^=D[p];}
   }
   U z=A[n-1];R s=1u<<(n-1);
   while(z){int p=__builtin_ctzll(z);if(!B[p])break;z^=B[p];s^=D[p];}
   if(z)continue;
   U x=0;for(R l=s;l;l&=l-1)x^=C[__builtin_ctz(l)];
   if(!x)continue;
   bool pass=true;
   for(auto &q:Q){bool ok=false;for(U h:q)if(!__builtin_parityll(x&h)){ok=true;break;}if(!ok){pass=false;break;}}
   if(pass){cout<<u<<" "<<s<<" "<<x<<"\n";zc++;if(zc>100)break;}
  }
  cout<<"0 0 0"<<endl;
 }
}
