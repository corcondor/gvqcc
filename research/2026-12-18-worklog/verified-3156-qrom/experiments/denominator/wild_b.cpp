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
int wanted(int have){
 int ret=0;for(int i=1;i<16;i++)if(!(have>>i&1)){
  bool ok=true;for(int j=1;j<16;j++)if(have>>j&1)if((j^i)<i)ok=false;
  if(ok)ret|=1<<i;
 }
 return ret;
}
void test(const W&T,const W&targets,int have,V order,const V&B){
 if(have==65535){
  stats[15]++;cout<<"SOL";for(auto x:order)cout<<" "<<x;for(auto x:B)cout<<" "<<x;cout<<endl;return;
 }
 int want=wanted(have);auto L=expand(T);int half=L.size()/2;
 for(int a=2;a<half&&want;a+=2){
  Span<ul> S;ul x=L[a],mask=T[0]^x;
  for(auto t:T)S.push(t&mask);
  int pass=0;
  for(int k=want;k;k&=k-1){int i=__builtin_ctz(k);if(!S.reduce(targets[i]&mask))pass|=1<<i;}
  if(!pass)continue;
  Span<ul>P;for(auto t:T){P.push(t);P.push(t&x);}
  for(int k=pass;k;k&=k-1){int i=__builtin_ctz(k);if(!P.reduce(targets[i])){
   want^=1<<i;stats[6+order.size()+1]++;int nh=have;
   for(int j=0;j<16;j++)if(have>>j&1)nh|=1<<(i^j);
   test(extend(T,targets[i]),targets,nh,extend(order,u(i)),B);
  }}
 }
}
set<V>checked;
void mixed(const V&B,u a,int j){
 u extra=(a^Y)&~pairmask;
 ul w=D[0]^lift(Z);
 W T;for(u x:B)T.push_back(lift(x));T.push_back(w);
 auto A=expand(W(D,D+4));
 if(extra){
  ul e=1ull<<47;
  for(int k=0;k<32;k++)if(extra>>k&1){
   auto idx=lift0[k];
   for(auto &t:T)if(t&idx)t^=e;
   T.back()^=e;
   for(auto &t:A)if(t&idx)t^=e;
   e<<=1;
  }
 }
 T.push_back(A[j]);stats[7]++;
 auto E=extend(B,a);test(T,A,1|(1<<j),{u(j)},E);
}
void check(const V&B){
 Span<u>P;for(auto x:B)P.push(x&pairmask);if(P.reduce(Y&pairmask))return;stats[1]++;
 int want=0;for(int i=1;i<16;i++)if(!P.reduce(target[i].d))want|=1<<i;
 if(want==2&&__builtin_popcount(P.mask)==B.size())return;
 stats[2]++;
 auto L=expand(B);V ys;
 for(auto a:L)if(!((a^Y)&pairmask))ys.push_back(a);
 for(auto b:L){
  if(!b)continue;
  u slope=b&pairmask;
  for(int i=1;i<16;i++)if((want>>i&1)&&target[i].d==slope){
   if(i==1&&b==~0u)continue;
   bool hit=false;for(auto a:ys)if(!((a^Y)&b)){hit=true;break;}
   if(!hit)continue;
   stats[3]++;u g=target[i].s^(target[i].m&b);
   Span<u>S;for(auto x:B){S.push(x);S.push(x&b);}
   if(S.reduce(g))continue;
   stats[4]++;
   if(!checked.insert(extend(extend(key(B),b),u(i))).second)continue;
   for(auto a:ys)if(!((a^Y)&b))mixed(B,a,i);
  }
 }
}
V products(const V &B){
 Span<u>S(B);auto A=expand(B);int n=A.size();V out;out.reserve(n*n/24);
 for(int i=2;i<n;i+=2)for(int j=i+2;j<n;j+=2)if((i^j)>j){
  u h=S.reduce(A[i]&A[j]);if(h)out.push_back(h);
 }
 sort(out.begin(),out.end());out.erase(unique(out.begin(),out.end()),out.end());return out;
}

set<V> escaped;
int demands;
V cache3;
void witness(const V&B,u h,u a,int j){
 if(++demands==8)cache3=products(B);
 if(demands>=8){
  if(!binary_search(cache3.begin(),cache3.end(),Span<u>(B).reduce(h)))return;
 }else{
  auto L=expand(B);int n=L.size()/2;bool hit=false;
  for(int k=2;k<n;k+=2){
   auto x=L[k];Span<u>T;for(auto v:B)T.push(v&x);
   if(T.reduce(x&h))continue;
   Span<u>S(B);for(auto v:B)S.push(v&x);
   if(S.reduce(h))continue;
   hit=true;break;
  }
  if(!hit)return;
 }
 if(!escaped.insert(extend(extend(key(extend(B,h)),a),u(j))).second)return;
 stats[5]++;mixed(extend(B,h),a,j);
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
  stats[10]++;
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
void run(const V&B){ demands=0;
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
  c++;if(c<=105)continue;auto E=extend(B,h);
  for(auto t:products(E)){
   auto U=extend(E,t);if(!seen.insert(key(U)).second)continue;
   for(auto v:products(U)){stats[0]++;run(extend(U,v));}
  }
  if(c>=106){cerr<<clock()*1./CLOCKS_PER_SEC<<" "<<c<<" ";for(int i=0;i<14;i++)cerr<<stats[i]<<" ";cerr<<endl;}
 }
}
