#include<bits/stdc++.h>
using namespace std;
using u=unsigned;using l=unsigned long long;using z=__uint128_t;
struct S{
 z m=0,b[96];
 int low(z v)const{return l(v)?__builtin_ctzll(v):64+__builtin_ctzll(v>>64);}
 inline z red(z v)const{while(z k=v&m)v^=b[low(k)];return v;}
 inline bool add(z v){v=red(v);if(!v)return 0;b[low(v)]=v;m|=v&-v;return 1;}
};
z X[17],D[16],A[4096],W[1<<18];int cw[1<<18],Count=0;u st[8];int seed;
vector<u>sols;
void rec(vector<z> T,int have,int n,vector<int>o,int h){
 st[n]++;
 if(n==4){
  cout<<seed<<" "<<h;for(int i:o)cout<<" "<<i;cout<<endl;return;
 }
 int want=0;
 for(int i=1;i<16;i++)if(!(have>>i&1)){
  bool can=1;for(int j=0;j<16;j++)if(have>>j&1&&(i^j)<i)can=0;
  if(can)want|=1<<i;
 }
 S lin;
 for(z x:T)lin.add(x);
 int mask=0;for(int i=0;i<T.size();i++)for(int j=0;j<i;j++)lin.add(T[i]&T[j]);
 for(int i=1;i<16;i++)if(want>>i&1&&lin.red(D[i]))want^=1<<i;
 if(!want)return;
 st[n+4]++;
 z a=0;
 for(int i=1;i<(1<<(T.size()-2))&&want;i++){
  a^=T[1+__builtin_ctz(i)];
  S B;for(z x:T)B.add(x&a);
  int p=0;for(int j=want;j;j&=j-1){int k=__builtin_ctz(j);if(!B.red(a&D[k]))p|=1<<k;}
  if(!p)continue;
  for(z x:T)B.add(x);
  for(int j=p;j;j&=j-1){
   int k=__builtin_ctz(j);
   if(!B.red(D[k])){
    want^=1<<k;auto R=T;R.push_back(D[k]);auto O=o;O.push_back(k);
    int g=have;for(int l=0;l<16;l++)if(have>>l&1)g|=1<<(l^k);
    rec(R,g,n+1,O,h);
   }
  }
 }
}

struct Tr{
 z m=0,b[96];int w[96];
 int low(z v)const{return l(v)?__builtin_ctzll(v):64+__builtin_ctzll(v>>64);}
 int add(z v,int s){while(z k=v&m){int j=low(k);v^=b[j];s^=w[j];}if(!v)return s;b[low(v)]=v;w[low(v)]=s;m|=v&-v;return 0;}
};
struct hh{size_t operator()(z x)const{return hash<l>()(l(x))^hash<l>()(l(x>>64))*0x9e3779b9;}};
int main(int argc,char**argv){
 for(auto &x:X){if(&x==X+12||&x==X+11)continue;l a,b;cin>>a>>b;x=z(b)<<64|a;}
 for(int i=1;i<2048;i++)A[i]=A[i&(i-1)]^X[__builtin_ctz(i)];
 for(int i=1;i<16;i++)D[i]=D[i&(i-1)]^X[13+__builtin_ctz(i)];
 S initial;for(int i=0;i<11;i++)initial.add(X[i]);
 int count=0;unordered_set<z,hh> used;
 for(int a=2;a<1024;a+=2)if(!(a&192))for(int b=a+2;b<2048;b+=2)if(!(b&192)&&(a^b)>b){
  z p=A[a]&A[b],r=initial.red(p);if(!r||!used.insert(r).second)continue;
  if(count++%atoi(argv[2])!=atoi(argv[1]))continue;
  seed=(a<<12)|b;X[11]=p;
  for(int i=0;i<2048;i++)A[i+2048]=A[i]^X[11];
  S base,Q;for(int i=0;i<12;i++){base.add(X[i]);for(int j=0;j<=i;j++)Q.add(X[i]&X[j]);}
  unordered_map<z,pair<int,int>,hh> ok;
  for(int k=2;k<4096;k++){
    S t;
    for(int i=0;i<12;i++)t.add(X[i]&(X[0]^A[k]));
    int need=0;for(int j=1;j<16;j++)if(!t.red(D[j]&(X[0]^A[k])))need|=1<<j;
    if(!need)continue;
    // restriction to B=1. Any affine F on B=0 extends using the same preimage plus a free shift.
    Tr M;for(int i=0;i<12;i++)M.add(X[i]&A[k],0);
    for(int x=2;x<2048;x+=2){
     Tr G=M;int ker[13]={},nc=0;z a=A[x]&A[k];
     for(int p=1;p<12;p++){
      int v=G.add(a&X[p],1<<p);if(v)ker[nc++]=v;
     }
     for(int d=need;d;d&=d-1){
      int j=__builtin_ctz(d);z y=D[j]&A[k];int u=0;
      while(z i=y&G.m){int w=G.low(i);u^=G.w[w];y^=G.b[w];}
      if(y)continue;
      for(int i=0;i<(1<<nc);i++){
       if(i)u^=ker[__builtin_ctz(i)];if(u<=x||(u^x)<=u)continue;
       z f=A[x]&A[u],r=base.red(f);if(!r)continue;
       auto &e=ok[r];e.first=(x<<12)|u;e.second|=1<<j;
      }
     }
    }
  }
  for(int j=1;j<16;j++)if(!Q.red(D[j])){
   unordered_map<z,int,hh>P;P.reserve(750000);
   for(int x=2;x<2048;x+=2)for(int y=x+2;y<4096;y+=2)if((x^y)>y){
    z f=base.red(A[x]&A[y]);if(f)P[f]=(x<<12)|y;
   }
   z tar=base.red(D[j]);for(auto&e:P)if(P.count(tar^e.first)){auto&z=ok[e.first];z.first=e.second;z.second|=1<<j;}
  }
  for(auto &e:ok){
   int h=e.second.first;z w=A[h>>12]&A[h&4095];vector<z>T(X,X+12);T.push_back(w);
   for(int k=1;k<16;k++)if(e.second.second>>k&1){
    T.push_back(D[k]);rec(T,1|(1<<k),1,{k},h);T.pop_back();
   }
  }
  cerr<<count<<" "<<seed<<" "<<ok.size()<<" "<<st[1]<<" "<<st[4]<<" "<<clock()*1./CLOCKS_PER_SEC<<endl;
 }
}
