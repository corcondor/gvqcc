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
struct Profile{
 u m=0,s=0,d=0;
};
Profile target[16];u pairmask=0;
void init(){
 ul w=D[0]^lift(Z);for(int i=0;i<32;i++)if(__builtin_popcountll(lift0[i])==2)pairmask|=1u<<i;
 for(int j=1;j<16;j++){
  ul f=0;for(int k=0;k<4;k++)if(j>>k&1)f^=D[k];
  for(int i=0;i<32;i++){
   ul a=lift0[i]&w,b=lift0[i]&~w;
   if(a&&b){assert(__builtin_popcountll(a)==1);if((a&f)!=0 != ((b&f)!=0))target[j].d|=1u<<i;}
   if(!b)target[j].m|=1u<<i;
   if((b?b:a)&f)target[j].s|=1u<<i;
  }
 }
}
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
 if(order.size()>=3){
  stats[15]++;cout<<"SOL";for(auto x:order)cout<<" "<<x;for(auto x:B)cout<<" "<<x;cout<<endl;return;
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


void mixed(const V&B,u a,int j){
 auto L=expand(YZ(o,o+4));YZ T;for(auto b:B)T.push_back(physical(b));T.push_back(low[0]);T.push_back(low[1]);
 auto w=physical(a);T.push_back((low[0]^w)&(low[1]^w));T.push_back(L[j]);stats[7]++;
 test(T,L,1|(1<<j),{u(j)},extend(B,a));
}
V products(const V &B){
 Span<u>S(B);auto A=expand(B);int n=A.size();V out;out.reserve(n*n/24);
 for(int i=2;i<n;i+=2)for(int j=i+2;j<n;j+=2)if((i^j)>j){
  u h=S.reduce(A[i]&A[j]);if(h)out.push_back(h);
 }
 sort(out.begin(),out.end());out.erase(unique(out.begin(),out.end()),out.end());return out;
}

set<V> escaped;
void witness(const V&B,u h,u a,int j){
 if(!escaped.insert(extend(extend(key(extend(B,h)),a),u(j))).second)return;
 auto L=expand(B);int n=L.size()/2;
 for(int k=2;k<n;k+=2){
  auto x=L[k];Span<u>T;for(auto v:B)T.push(v&x);
  if(T.reduce(x&h))continue;
  Span<u>S(B);for(auto v:B)S.push(v&x);
  if(S.reduce(h))continue;
  stats[5]++;mixed(extend(B,h),a,j);return;
 }
}
struct Tracer{
 u b[32]={},m[32]={},pivot=0;u ker[12];int nk=0;
 void push(u x,u v){
  while(u j=x&pivot){int k=__builtin_ctz(j);x^=b[k];v^=m[k];}
  if(!x){ker[nk++]=v;return;}
  int k=__builtin_ctz(x);pivot|=1u<<k;b[k]=x;m[k]=v;
 }
 u reduce(u x,u& y)const{
  while(u j=x&pivot){int k=__builtin_ctz(j);x^=b[k];y^=m[k];}return x;
 }
 bool contains(u x)const{u v=0;return !reduce(x,v);}
 template<class F>void each(u tgt,F f)const{
  u v=0;if(reduce(tgt,v))return;
  f(v);for(int i=1;i<(1<<nk);i++){v^=ker[__builtin_ctz(i)];f(v);}
 }
};
void fixed_b(const V&B,u b,int j){
 if(!b||b==~0u)return;
 stats[1]++;
 u g=target[j].s^(target[j].m&b);
 Span<u>S1;S1.push(Y&b);for(u x:B)S1.push(x&b);
 if(S1.reduce(g&b))return;
 stats[2]++;
 Span<u>S0;for(u x:B)S0.push(x&~b);
 if(!S0.reduce(g&~b)){
  stats[14]++;
  u mask=~b&~pairmask;
  for(u d=mask;;d=(d-1)&mask){u h=Y^d;
   if(!Span<u>(B).reduce(h)){/* h already in B, needs arbitrary fourth */}
   else witness(B,h,h,j);
   if(!d)break;
  }
 }else{
  Tracer R;u k=pairmask&~b;for(u x:B)R.push(x&k,x);
  R.each((g^Y)&k,[&](u c){
   u h=(Y&b)^((c^g)&~b);stats[3]++;
   witness(B,h,h,j);
  });
 }
}
void new_b(const V&B,u w,int j,bool inv){
 // If inv=0, w=a generated already. If inv=1, w=a+b.
 u s=target[j].d;
 u forbidden=inv?~(Y^w):(Y^w);
 u k=(pairmask|forbidden)&~s;u g=target[j].s^(target[j].m&s);
 stats[11]++;
 Tracer A;for(u x:B)A.push(x&k,x);
 A.each(g&k,[&](u c){
  stats[12]++;u e=g^c;
  u free=~(k|s|e);
  for(u r=free;;r=(r-1)&free){
   u b=r|s|e;
   if(b&&b!=~0u){
    Span<u>S;for(u x:B)S.push(x&b);
    if(!S.reduce(e)&&Span<u>(B).reduce(b)){
     u a=inv?w^b:w;
     stats[13]++;witness(B,b,a,j);
    }
   }
   if(!r)break;
  }
 });
}
void run(const V&B){
 Tracer A;for(auto x:B)A.push(x&pairmask,x);
 for(int i=1;i<16;i++){
  u s=target[i].d;
  A.each(s,[&](u b){fixed_b(B,b,i);});
  A.each(Y&pairmask,[&](u w){new_b(B,w,i,false);});
  A.each((Y&pairmask)^s,[&](u w){new_b(B,w,i,true);});
 }
}
int main(){
 init();V B(inputs,inputs+6);int c=0;set<V> seen;
 for(auto h:products(B)){
  c++;if(c<11||c>20)continue; auto E=extend(B,h);
  for(auto t:products(E)){
   auto U=extend(E,t);if(!seen.insert(key(U)).second)continue;
   for(auto v:products(U)){stats[0]++;run(extend(U,v));}
  }
  if(c%5==0||c==1){cerr<<clock()*1./CLOCKS_PER_SEC<<" "<<c<<" ";for(int i=0;i<16;i++)cerr<<stats[i]<<" ";cerr<<endl;}
 }
}
