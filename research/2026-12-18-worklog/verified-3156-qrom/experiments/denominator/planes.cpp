#include<bits/stdc++.h>
using namespace std;
using u=unsigned;using ul=unsigned long long;using big=__uint128_t;
#include "full.h"
int idx(big x){return ul(x)?__builtin_ctzll(x):64+__builtin_ctzll(x>>64);}
struct R{
 big b[95]={};ul m[95];
 ul push(big x,ul y){
  while(x){int k=idx(x);if(b[k]){x^=b[k];y^=m[k];}else {b[k]=x;m[k]=y;return 0;}}
  return y;
 }
};
int main(){
 big v[17];R S;
 for(int i=0;i<=16;i++){
  ul a,b;cin>>a>>b;v[i]=big(a)+(big(b)<<64);assert(!S.push(v[i],1ull<<i));
 }
 vector<big> L(1<<17);for(int i=1;i<(1<<17);i++)L[i]=L[i&(i-1)]^v[__builtin_ctz(i)];
 int count=0;
 for(u a=2;a<(1<<17);a+=2){
  R P=S;
  ul B[17];int l=0;
  for(int j=1;j<=16;j++){
   ul m=P.push(L[a]&v[j],1ull<<(j+20));if(m)B[l++]=m;
  }
  ul x=0;
  for(int i=1;i<(1<<l);i++){
   x^=B[__builtin_ctz(i)];
   u b=x>>20,c=x&((1<<17)-1);
   if(!(a<b&&b<(a^b)))continue;
   assert(L[c]==(L[a]&L[b]));
   cout<<a<<" "<<b<<" "<<(c&~1u)<<"\n";count++;
  }
 }
 cerr<<"pairs "<<count<<endl;
}
