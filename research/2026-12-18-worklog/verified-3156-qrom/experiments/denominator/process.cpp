#include<bits/stdc++.h>
using namespace std;
using u=unsigned; using ul=unsigned long long;
#include "data.h"
long stats[32];
template<class T> struct Span{
 static constexpr int n=sizeof(T)*8;
 T v[n]={}; T mask=0;
 inline T reduce(T x)const{while(T j=x&mask) x^=v[__builtin_ctzll(j)];return x;}
 inline bool push(T x){
  x=reduce(x);if(!x)return false;
  int j=__builtin_ctzll(x);mask|=T(1)<<j;v[j]=x;return true;
 }
 void rref(){for(int j=n-1;j>=0;j--) if(v[j])v[j]=reduce_except(j);}
 T reduce_except(int j)const{T x=v[j], m=mask^(T(1)<<j);while(T k=x&m)x^=v[__builtin_ctzll(k)];return x;}
 template<class V>Span(const V&inp){for(T x:inp)push(x);}
 Span(){}
};
template<class T>vector<T> expand(vector<T>const&B){vector<T>ans(1<<B.size());int i=1;for(T x:B){for(int j=0;j<i;j++)ans[i+j]=ans[j]^x;i*=2;}return ans;}
ul lift(u x){ul m=0;while(x){m^=lift0[__builtin_ctz(x)];x&=x-1;}return m;}
using V=vector<u>;using W=vector<ul>;
template<class T>vector<T> extend(vector<T> B,T h){B.push_back(h);return B;}
V key(const V&v){Span<u> S(v);S.rref();V r;for(u x:S.v)if(x)r.push_back(x);return r;}
set<V>done;
#include "full.h"
big physical(u x){big m=0;while(x){m^=lift1[__builtin_ctz(x)];x&=x-1;}return m;}
using YZ=vector<big>;
struct S95{
 big b[95]={};
 big reduce(big x)const{
  while(x){int i=ul(x)?__builtin_ctzll(ul(x)):64+__builtin_ctzll(ul(x>>64));if(!b[i])break;x^=b[i];}return x;
 }
 void push(big x){x=reduce(x);if(x)b[ul(x)?__builtin_ctzll(ul(x)):64+__builtin_ctzll(ul(x>>64))]=x;}
};
void test(const YZ&T, const YZ& targets,int have,V order,const V& B){
 if(have==65535){
  stats[12]++;cout<<"SOL";for(auto x:order)cout<<" "<<x;for(auto x:B)cout<<" "<<x;cout<<endl;return;
 }
 int want=0;for(int i=1;i<16;i++)if(!(have>>i&1)){
  bool ok=true;for(int j=1;j<16;j++)if(have>>j&1)if((j^i)<i)ok=false;
  if(ok)want|=1<<i;
 }
 auto L=expand(T);
 // every affine two-plane has a nonconstant element in any codim-one subspace
 int half=L.size()/2;
 for(int a=2;a<half&&want;a+=2){
  S95 S;
  big x=L[a], mask=T[0]^x;
  for(auto t:T)S.push(t&mask);
  int pass=0;
  for(int k=want;k;k&=k-1){int i=__builtin_ctz(k);if(!S.reduce(targets[i]&mask))pass|=1<<i;}
  if(!pass)continue;
  S95 P;for(auto t:T){P.push(t);P.push(t&x);}
  for(int k=pass;k;k&=k-1){int i=__builtin_ctz(k);if(!P.reduce(targets[i])){
   want^=1<<i;stats[6+order.size()+1]++;int nh=have;
   for(int j=0;j<16;j++)if(have>>j&1)nh|=1<<(i^j);
   test(extend(T,targets[i]),targets,nh,extend(order,u(i)),B);
  }}
 }
}

int main(){
 int n=0;
 while(true){
  V B(11);if(!(cin>>B[0]))break;
  for(int i=1;i<11;i++)cin>>B[i];
  YZ T;for(u x:B)T.push_back(physical(x));T.push_back(low[0]);T.push_back(low[1]);
  auto A=expand(YZ(o,o+4));test(T,A,1,{},B);n++;
 }
 cerr<<"processed "<<n<<" ";for(int j=7;j<=12;j++)cerr<<stats[j]<<" ";cerr<<endl;
}
