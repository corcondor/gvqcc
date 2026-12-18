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
void check(const V&B){
 auto k=key(B);
 if(!done.insert(k).second)return;
 stats[6]++;
 auto L=expand(B);int want=65532;
 for(u a:L){
  u slope=a&pairmask;
  for(int j=2;j<16;j++)if(want>>j&1 && target[j].d==slope){
   u g=target[j].s^(target[j].m&a);
   Span<u> S;for(u b:B){S.push(b);S.push(b&a);}
   if(S.reduce(g))continue;
   W T;for(u x:B)T.push_back(lift(x));T.push_back(D[0]^lift(Z));
   auto A=expand(W(D,D+4));T.push_back(A[j]);
   want^=1<<j;stats[7]++;
   test(T,A,1|(1<<j),{u(j)},B);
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
 for(auto f:{Y}){
  reach(B,ps,f,[&](u h,bool direct){
   if(!direct&& !seen.insert(h).second) return;
   if(!direct && (S.reduce(Y)==h||S.reduce(Z)==h||S.reduce(Y^Z)==h))return;
   stats[3]++;auto C=extend(B,h);u g=f==Y?Z:Y;
   assert(!direct);check(extend(C,f));
  });
 }
}
int main(int argc,char**argv){
 init();V B(inputs,inputs+6);auto ps=products(B);int count=0;set<V> seen;
 if(argc>1&&string(argv[1])=="orig"){for(int j=0;j<6;j++)if(j!=4)B.push_back(prefix[j]);check(B);return 0;}
 for(u h:ps){
  auto C=extend(B,h);stats[0]++;count++;
  for(u g:products(C)){
   auto E=extend(C,g);if(!seen.insert(key(E)).second)continue;
   stats[1]++;process(E);
  }
  if(count%5==0 || count<3){cerr<<clock()*1./CLOCKS_PER_SEC<<" ";for(int j=0;j<16;j++)cerr<<stats[j]<<" ";cerr<<endl;}
 }
}
