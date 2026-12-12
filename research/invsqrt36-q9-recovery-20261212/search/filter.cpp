#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
const __uint128_t F=(__uint128_t(0x5fa07e85e85e0785ULL)<<64)|0xe1e1e1871c719cccULL;
struct G{
 U row[64]={};
 void add(U v){while(v){int k=63-__builtin_clzll(v);if(!row[k]){row[k]=v;break;}v^=row[k];}}
 U red(U v)const{U r=0;while(v){int k=63-__builtin_clzll(v);if(row[k])v^=row[k];else{U m=1ULL<<k;r|=m;v^=m;}}return r;}
};
int main(){
 int d;U A[11];
 for(int i=0;i<6;i++){A[i]=0;for(int j=0;j<64;j++)A[i]|=U(j>>i&1)<<j;}
 while(cin>>d){
  for(int i=6;i<11;i++)cin>>A[i];
  int k=31-__builtin_clz(d);U target=0,delta=0;
  for(int j=0;j<64;j++){int x=j+(j&~((1<<k)-1));target|=U(F>>x&1)<<j;delta|=U((F>>x^F>>(x^d))&1)<<j;}
  G B;B.add(-1);for(U v:A)B.add(v);
  assert(!B.red(delta));
  for(U v:A)B.add(v&delta);
  G W=B; for(auto u:A)for(auto v:A)W.add(u&v); if(W.red(target)) continue;
 cout<<d;for(int i=6;i<11;i++)cout<<" "<<A[i];cout<<endl;
 }
}
