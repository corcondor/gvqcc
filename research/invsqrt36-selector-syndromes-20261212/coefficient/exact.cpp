#include <bits/stdc++.h>
using namespace std;using U=__uint128_t;using V=uint64_t;
inline int z(U x){return (V)x?__builtin_ctzll(x):64+__builtin_ctzll(x>>64);}
inline int ct(V x){return __builtin_ctzll(x);}
inline bool r2(V x){
 x>>=10;if(!x)return true;
 int a=ct(x),i=0,p=0;while(a>=p+i)p+=i++;
 int j=a-p;V u=0,v=0;
 for(int k=0;k<9;k++){
   auto c=[&](int l){return (k!=l)&&((x>>(max(k,l)*(max(k,l)-1)/2+min(k,l)))&1);};
   if(c(i))u|=1<<k;if(c(j))v|=1<<k;}
 for(int k=1;k<9;k++){V t=((v>>k&1?u:0)^(u>>k&1?v:0));if(((t^x)&((1u<<k)-1)))return false;x>>=k;}
 return true;
}
struct Solver{
 U X[10],L[1024],f,c,Z[46];V A[95],ban[10];int nz=0;
 void init(){
  for(int u=0;u<10;u++)Z[nz++]=X[u];
  for(int i=1;i<10;i++)for(int j=1;j<i;j++){ban[i]|=1ull<<nz;ban[j]|=1ull<<nz;Z[nz++]=X[i]&X[j];}
  for(int j=1;j<10;j++)ban[j]|=1ull<<j;
  for(int i=0;i<95;i++){V a=0;for(int j=0;j<46;j++)if(Z[j]>>i&1)a|=1ull<<j;A[i]=a;}
  L[0]=0;for(int i=1;i<1024;i++)L[i]=L[i&(i-1)]^X[ct(i)];
 }
 bool one(U t,U r=0){
  U w[11];int h=0;
  if(__builtin_popcountll(V(t))+__builtin_popcountll(V(t>>64))>=44){
    U E[95]={};for(int k=0;k<46+(r?10:0);k++){
      U u=(k<46?Z[k]:r&X[k-46])&t;
      while(u){int j=z(u);if(!E[j]){E[j]=u;break;}u^=E[j];}
    }
    U u=f&t;while(u){int j=z(u);if(!E[j])return false;u^=E[j];}
  }

  for(int j=0;j<11;j++){
    U a=(j==10?r:X[j])&t;for(int i=0;i<h;i++)if((a&w[i])&-w[i])a^=w[i];
    if(a)w[h++]=a;
  }
  U e=f&t;for(int i=0;i<h;i++)if((e&w[i])&-w[i])e^=w[i];if(!e)return true;
  for(int i=2;i<1024;i+=2){U l=L[i]&t;U a[11];int ha=0;
   for(int j=1;j<11;j++){
     U b=l&(j==10?r:X[j]);for(int k=0;k<h;k++)if((b&w[k])&-w[k])b^=w[k];for(int k=0;k<ha;k++)if((b&a[k])&-a[k])b^=a[k];if(b)a[ha++]=b;
   }
   U u=e;for(int j=0;j<ha;j++)if((u&a[j])&-a[j])u^=a[j];if(!u)return true;
  }
  return false;
 }
 int solve(U t,int form){
  V b[46]={},removed=form?ban[ct(form&~1)]:0;int h=46-__builtin_popcountll(removed);
  U m=t;
  while(m){
    int pos=z(m);V x=A[pos]&~removed;if(form)x|=(V(f>>pos)&1)<<46;
    while(x){int j=ct(x);if(j==46)return 0;if(!b[j]){b[j]=x;h--;break;}x^=b[j];}
    m&=m-1;
  }
  if(!h&&!form)return 0;
  V K[47];int n=0;
  for(int q=45;q>=0;q--)if(!b[q]&&!(removed>>q&1)){
   V x=1ull<<q;for(int i=q-1;i>=0;i--)if(__builtin_parityll(b[i]&x))x|=1ull<<i;K[n++]=x;
  }
  if(n>14){
     for(int a=2;a<1024;a+=2){
      if(form&&(a&(1<<ct(form&~1))))continue;
      U eq[95]={};int m[95]={},k[20]={},h=0;
      for(int j=0;j<20;j++)if((j<10||j>10)&&(!form||j%10!=ct(form&~1))){
        U w=t&X[j%10]&(j>=10?L[a]:c);int v=1<<j;
        while(w){int i=z(w);if(!eq[i]){eq[i]=w;m[i]=v;break;}w^=eq[i];v^=m[i];}
        if(!w)k[h++]=v;
      }
      int v=0;
      if(form){U w=t&f;while(w){int j=z(w);if(!eq[j])break;w^=eq[j];v^=m[j];}if(w)continue;}
      auto test=[&](int v){
         int d=v>>10;
         if(!form){U act=L[v&1023]^(L[d]&L[a]);if(act&&one(c^act))return true;}
         else if(!d){for(int y=2;y<1024;y+=2)for(int j=y+2;j<1024;j+=2)if((y^j)>j&&one(c^t,L[y]&L[j]))return true;}
         else if(a<d&&d<(a^d)){
            for(U s:{L[a],L[a]^L[form]})for(U r:{L[d],L[d]^L[form]})if(one(c^t,s&r))return true;
         }
         return false;
      };
      if(form&&!(v>>10)){if(test(v))return 1;return 0;}
      for(int j=0;j<(1<<h);j++){if(j)v^=k[ct(j)];if(test(v))return 1;}
     }
     return 0;
  }
V u=0;
  if(form){u=1ull<<46;for(int i=45;i>=0;i--)if(__builtin_parityll(b[i]&u))u|=1ull<<i;u^=1ull<<46;}
  for(int i=0;i<(1<<n);i++){
   if(i)u^=K[ct(i)];
   if(!u&&!form)continue;if(!r2(u))continue;
   U p=0;for(V j=u;j;j&=j-1)p^=Z[ct(j)];
   if(!form){if(one(c^p))return 1;}
   else{
     if(!(u>>10)){ // F affine on t. Other side may use any R
      for(int a=2;a<1024;a+=2)for(int d=a+2;d<1024;d+=2)if((a^d)>d&&one(c^t,L[a]&L[d]))return 1;
     }else{
      // F = R + affine on t. Extend R. A rank-two quadratic on t has exactly four lifted planes.
      V x=u>>10;int k=ct(x),a=0,d=0;while(k>=d+a)d+=a++;int j=k-d;V y=0,v=0;
      for(int i=0;i<9;i++){auto b=[&](int l){return (i!=l)&&((x>>(max(i,l)*(max(i,l)-1)/2+min(i,l)))&1);};if(b(a))y|=2<<i;if(b(j))v|=2<<i;}
      for(U s:{L[y],L[y]^L[form]})for(U r:{L[v],L[v]^L[form]})if(one(c^t,s&r))return 1;
     }
   }
  }
  return 0;
 }
 int run(){
  init();
  V b[47]={};bool quad=true;
  for(int i=0;i<95;i++){V x=A[i]|V((f>>i)&1)<<46;while(x){int j=ct(x);if(j==46)quad=false;if(!b[j]){b[j]=x;break;}x^=b[j];}}
  if(quad)return 3;
  int pending=0;
  for(int i=0;i<1024;i++){int v=solve(f^L[i],0);if(v==1)return 1;if(v<0)pending=1;}
  for(int i=2;i<1024;i++){int v=solve(c^L[i],i);if(v==1)return 2;if(v<0)pending=1;}
  return pending?-1:0;
 }
};
int main(){
 U X[128]={},f=0;int n=0;
 int i,a;ifstream idx("idx.txt");while(idx>>i>>a){for(int j=0;j<128;j++)if(__builtin_parity(i&j))X[j]|=U(1)<<n;f|=U(a)<<n++;}
 assert(n==95);int u,v,l,d,cnt=0;
 while(cin>>u>>v>>l>>d){
  Solver s{};s.c=s.X[0]=(U(1)<<95)-1;s.f=f;
  for(int j=0;j<7;j++)s.X[j+1]=X[1<<j];s.X[8]=X[u]&X[v];s.X[9]=X[l]&(X[d&127]^(d>>7?s.X[8]:0));int a=s.run();
  if(a)cout<<u<<' '<<v<<' '<<l<<' '<<d<<' '<<a<<endl;
  if(++cnt%100==0)cerr<<cnt<<' '<<1.*clock()/CLOCKS_PER_SEC<<endl;
 }
 cerr<<"tested "<<cnt<<endl;
}
