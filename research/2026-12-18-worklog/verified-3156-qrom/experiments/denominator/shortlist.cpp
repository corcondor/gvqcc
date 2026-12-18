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
V products(const V &B){
 Span<u>S(B);auto A=expand(B);int n=A.size();V out;out.reserve(n*n/24);
 for(int i=2;i<n;i+=2)for(int j=i+2;j<n;j+=2)if((i^j)>j){
  u h=S.reduce(A[i]&A[j]);if(h)out.push_back(h);
 }
 sort(out.begin(),out.end());out.erase(unique(out.begin(),out.end()),out.end());return out;
}
#include "g.h"
using X=vector<int>;
Span<u> G;
namespace inv{
 vector<V> req;
 map<u,int>idx;
 vector<int>idtable;
 vector<X> back;
 int indexof(u x){
  auto it=idx.find(x);return it==idx.end()?-1:it->second;
 }
 void init(){
  for(auto x:vecG)G.push(x);
  ifstream in("required.txt");int n;V all;Span<u>I(V(inputs,inputs+6));
  while(in>>n){V s;for(int i=0;i<n;i++){u x;in>>x;s.push_back(I.reduce(x));}
   auto vs=expand(s);int j=req.size();
   for(auto x:vs)if(x){
    assert(!G.reduce(x));
    if(!idx.count(x)){int i=back.size();idx.emplace(x,i);back.emplace_back();}
    back[idx[x]].push_back(j);
   }
   req.push_back(s);
  }
 }
}
struct Proj{
 u tab[4][256];
 Proj(const Span<u>&S){
  for(int j=0;j<4;j++){tab[j][0]=0;for(int i=0;i<8;i++){
   u r=S.reduce(1u<<(8*j+i));for(int k=0;k<(1<<i);k++)tab[j][k+(1<<i)]=tab[j][k]^r;
  }}
 }
 u reduce(u x)const{return tab[0][x&255]^tab[1][x>>8&255]^tab[2][x>>16&255]^tab[3][x>>24];}
};
#include "req.h"
using Line=array<u,3>;
unordered_map<u,vector<u>> targets;
u rep[8192];
Span<u> SI;
struct Coding{
 u b[32]={},m[32]={},p=0;
 void push(u x,u y){
  while(u j=x&p){int k=__builtin_ctz(j);x^=b[k];y^=m[k];}assert(x);int k=__builtin_ctz(x);
  b[k]=x;m[k]=y;p|=1u<<k;
 }
 u code(u x)const{
  u y=0;while(x){int k=__builtin_ctz(x);assert(b[k]);x^=b[k];y^=m[k];}return y;
 }
};
Coding cod;
u pairkey(u x,u y){u z=x^y;if(x>y)swap(x,y);if(z<y)y=z;if(y<x)swap(x,y);return x<<13|y;}
void prep(){
 for(auto x:inputs){cod.push(x,0);SI.push(x);}
 for(int i=0;i<13;i++)cod.push(g13[i],1<<i);
 for(int i=1;i<8192;i++)rep[i]=rep[i&(i-1)]^g13[__builtin_ctz(i)];
 ifstream in("req.in");u x[7];while(in>>x[0]){
  for(int i=1;i<7;i++)in>>x[i];
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if((x[i]^x[j])>x[j]){
   for(auto k:x)if(k!=x[i]&&k!=x[j]&&k!=(x[i]^x[j])){targets[pairkey(x[i],x[j])].push_back(k);break;}
  }
 }
 cerr<<"lines "<<targets.size()<<endl;
}
set<V> hit;
bool can(const V&B,u target){
 auto A=expand(B);int n=A.size()/2;
 for(int a=2;a<n;a+=2){
  u x=A[a];Span<u>S;for(u v:B)S.push(v&x);
  if(S.reduce(x&target))continue;
  Span<u>P(B);for(u v:B)P.push(v&x);
  if(!P.reduce(target))return true;
 }
 return false;
}
void save(const V&B){
 if(hit.insert(key(B)).second){stats[1]++;for(auto x:B)cout<<x<<" ";cout<<"\n";}
}
void finish(const V&B, const V& dirs){
 auto D=expand(dirs);int n=D.size();set<u>seen;
 Span<u> S(B);
 for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)if((i^j)>j){
  auto it=targets.find(pairkey(D[i],D[j]));if(it==targets.end())continue;
  for(auto k:it->second){
   u x=S.reduce(rep[k]);if(!seen.insert(x).second)continue;
   stats[2]++;
   if(!x){stats[3]++;for(auto t:products(B))save(extend(B,t));return;}
   if(can(B,x)){stats[4]++;save(extend(B,x));}
  }
 }
}
void explore(const V&B,V extra,V dirs){
 Span<u>S=G;for(auto b:B)S.push(b);
 int n=B.size();stats[n*2]++;if(extra.size()<2)stats[n*2+1]++;
 if(n>=10){finish(B,dirs);return;}
 auto U=expand(B);
 auto T=Span<u>(B);
 int N=U.size();
 V vs;
 if(extra.size()>=2){
  Proj P(S);
  for(int l=2;l<N;l*=2)for(int i=l;i<2*l;i+=2)for(int j=l*2;j<N;j+=2)if(!(j&l)){
   auto x=U[i]&U[j];
   if(!P.reduce(x)){u r=T.reduce(x);if(r)vs.push_back(r);}
  }
 }else{
  for(int l=2;l<N;l*=2)for(int i=l;i<2*l;i+=2)for(int j=l*2;j<N;j+=2)if(!(j&l)){
   auto x=U[i]&U[j];u r=T.reduce(x);if(r)vs.push_back(r);
  }
 }
 sort(vs.begin(),vs.end());vs.erase(unique(vs.begin(),vs.end()),vs.end());
 auto ext=expand(extra);
 for(u x:vs){
  u id=0;
  for(u h:ext)if(!G.reduce(h^x)){id=cod.code(h^x);assert(id);break;}
  if(!id)explore(extend(B,x),extend(extra,x),dirs);
  else explore(extend(B,x),extra,extend(dirs,id));
 }
}
int main(){
 inv::init();prep();V B(inputs,inputs+6);int c=0;for(u h:products(B)){
 if(G.reduce(h))explore(extend(B,h),{h},{});else explore(extend(B,h),{},{cod.code(h)});
 if(++c<5||c%5==0){cerr<<clock()*1./CLOCKS_PER_SEC<<" "<<c<<" ";for(int i=14;i<22;i++)cerr<<stats[i]<<" ";for(int i=1;i<=4;i++)cerr<<stats[i]<<" ";cerr<<endl;}
}}
