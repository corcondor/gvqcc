#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;using X=__uint128_t;
struct B{U l=0,h=0,g=0;
 int low(){return l?__builtin_ctzll(l):h?64+__builtin_ctzll(h):g?128+__builtin_ctzll(g):-1;}
 B operator^(B b){return {l^b.l,h^b.h,g^b.g};}
 B operator&(B b){return {l&b.l,h&b.h,g&b.g};}
 U parity(){return __builtin_parityll(l^h^g);}
};
B a[160],p[64],bas[160];
U T[160][160];
bool add(B b){int j;while((j=b.low())>=0){if(bas[j].low()<0){bas[j]=b;return true;}b=b^bas[j];}return false;}
int low(X v){return U(v)?__builtin_ctzll(U(v)):64+__builtin_ctzll(U(v>>64));}
B applyv(X g){B b;while(g){b=b^a[low(g)];g&=g-1;}return b;}
int main(){
 int r,n,m;cin>>r>>n>>m;assert(m<=64);
 for(int i=0;i<r;i++){cin>>a[i].l>>a[i].h>>a[i].g;assert(add(a[i]));}
 for(int i=0;i<m;i++)cin>>p[i].l>>p[i].h>>p[i].g;
 auto ext=[&](int i){
  for(int j=0;j<i;j++){
   U u=0;
   for(int t=0;t<m;t++)u|=(a[i]&a[j]&p[t]).parity()<<t;
   T[i][j]=T[j][i]=u;
  }
 };
 for(int i=0;i<r;i++)ext(i);
 mt19937_64 rng(11435);
 for(;r<n;r++){
  U K[160]={};
  X mask=(X(1)<<r)-1;
  X v=(X(rng())<<64|rng())&mask;
  for(X h=v;h;h&=h-1)for(int j=0;j<r;j++)K[j]^=T[low(h)][j];
  for(int k=1;;k++){
   int d=__builtin_ctz(k);v^=X(1)<<d;
   U b[64]={};X rec[64]={};
   for(int j=0;j<r;j++){
    U x=K[j]^=T[d][j];X y=X(1)<<j;
    while(x){
     int z=__builtin_ctzll(x);
     if(!b[z]){b[z]=x;rec[z]=y;break;}
     x^=b[z];y^=rec[z];
    }
    if(!x&&(y&~X(1))&&((y^v)&~X(1))){
     B s=applyv(v),t=applyv(y);
     if(add(s&t)){
      a[r]=s&t;ext(r);
      cout<<s.l<<' '<<s.h<<' '<<s.g<<' '<<t.l<<' '<<t.h<<' '<<t.g<<endl;
      cerr<<r<<' '<<k<<' '<<double(clock())/CLOCKS_PER_SEC<<endl;
      goto done;
     }
    }
   }
  }
  done:;
 }
}
