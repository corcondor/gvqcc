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
 if(have==255){
  stats[12]++;cout<<"SOL";for(auto x:order)cout<<" "<<x;for(auto x:B)cout<<" "<<x;cout<<endl;return;
 }
 int want=0;for(int i=1;i<8;i++)if(!(have>>i&1)){
  bool ok=true;for(int j=1;j<8;j++)if(have>>j&1)if((j^i)<i)ok=false;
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
   for(int j=0;j<8;j++)if(have>>j&1)nh|=1<<(i^j);
   test(extend(T,targets[i]),targets,nh,extend(order,u(i)),B);
  }}
 }
}
void check(const V&B){
 auto k=key(B);
 if(!done.insert(k).second)return;
 stats[6]++;YZ T;for(u x:B)T.push_back(physical(x));T.push_back(low[0]);T.push_back(low[1]);T.push_back(o[0]);
 auto A=expand(YZ(o+1,o+4));
 test(T,A,1,{},B);
}
V products(const V &B){
 Span<u>S(B);auto A=expand(B);int n=A.size();V out;out.reserve(n*n/24);
 for(int i=2;i<n;i+=2)for(int j=i+2;j<n;j+=2)if((i^j)>j){
  u h=S.reduce(A[i]&A[j]);if(h)out.push_back(h);
 }
 sort(out.begin(),out.end());out.erase(unique(out.begin(),out.end()),out.end());return out;
}
template<class Fn>
void reach(const V&B,const V&ps,u f,Fn emit){
 // Determine h in ps such that f can be generated in span(V,h) with 0 or 1 AND.
 Span<u>S(B);u tgt=S.reduce(f);assert(tgt);auto L=expand(B);int n=L.size();
 if(binary_search(ps.begin(),ps.end(),tgt)){
  emit(tgt,true);
  for(auto h:ps)if(h!=tgt)emit(h,false);
  return;
 }
 Span<u>Q(B);for(auto a:B)for(auto b:B)Q.push(a&b);
 if(!Q.reduce(f)){
  for(u h:ps)if(binary_search(ps.begin(),ps.end(),tgt^h))emit(h,false);
 }
 for(int i=2;i<n;i++){
  u a=L[i];Span<u>R;for(u b:B)R.push(b&~a);
  if(R.reduce(f&~a))continue;
  Span<u>T(B);for(u b:B)T.push(a&b);
  u g=T.reduce(f);stats[10]++;
  for(auto h:ps)if(T.reduce(h&a)==g)emit(h,false);
 }
}
void process(const V&B){
 auto ps=products(B);stats[2]+=ps.size();Span<u>S(B);set<u>seen;
 for(auto f:{Y,Z,Y^Z}){seen.clear();
  reach(B,ps,f,[&](u h,bool direct){
   if(!direct&& !seen.insert(h).second) return;
   if(!direct && (S.reduce(Y)==h||S.reduce(Z)==h||S.reduce(Y^Z)==h))return;
   stats[3]++;auto C=extend(B,h);u g=f==Y?Z:Y;
   if(direct){
    stats[11]++;auto qs=products(C);set<u>given;
    reach(C,qs,g,[&](u k,bool hit){
     if(!given.insert(k).second)return;
     auto E=extend(C,k);stats[4]++;
     if(hit){for(auto t:products(E))check(extend(E,t));}
     else check(extend(E,g));
    });
    return;
   }
   auto E=extend(C,f);Span<u>T(E);u target=T.reduce(g);
   auto A=expand(E);int n=A.size();
   for(int i=2;i<n;i+=2)for(int j=i+2;j<n;j+=2)if((i^j)>j){
    if(T.reduce(A[i]&A[j])==target){stats[5]++;check(extend(E,g));return;}
   }
  });
 }
}
int main(int argc,char**argv){
 V B(inputs,inputs+6);auto ps=products(B);int count=0;set<V> seen;
 if(argc>1&&string(argv[1])=="orig"){for(int j=0;j<6;j++)B.push_back(prefix[j]);check(B);return 0;}
 for(u h:ps){
  auto C=extend(B,h);stats[0]++;count++;
  for(u g:products(C)){
   auto E=extend(C,g);if(!seen.insert(key(E)).second)continue;
   stats[1]++;process(E);
  }
  if(count%5==0 || count<3){cerr<<clock()*1./CLOCKS_PER_SEC<<" ";for(int j=0;j<12;j++)cerr<<stats[j]<<" ";cerr<<endl;}
 }
}
