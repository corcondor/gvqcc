#include<bits/stdc++.h>
using namespace std;
using LL=unsigned long long;
struct T{LL a[4];
 T operator^(T r)const{for(int i=0;i<4;i++)r.a[i]^=a[i];return r;}
 T operator&(T r)const{for(int i=0;i<4;i++)r.a[i]&=a[i];return r;}
 void set(int i){a[i>>6]|=1ULL<<(i&63);}
 int low()const{for(int i=0;i<4;i++)if(a[i])return i*64+__builtin_ctzll(a[i]);return -1;}
 int count()const{return __builtin_popcountll(a[0])+__builtin_popcountll(a[1])+__builtin_popcountll(a[2])+__builtin_popcountll(a[3]);}
};
T F,C,X[512],M[256];
struct B{T w[256]={};int rank=0;
 void add(T t){while(true){int i=t.low();if(i<0)return;if(w[i].low()<0){w[i]=t;rank++;return;}t=t^w[i];}}
 T rem(T t){T h={};while(true){int i=t.low();if(i<0)return h;if(w[i].low()<0){h.set(i);t.a[i/64]^=1ull<<(i&63);}else t=t^w[i];}}
 int test(T t){while(true){int i=t.low();if(i<0)return 1;if(w[i].low()<0)return 0;t=t^w[i];}}
};
int main(){
 for(auto &w:C.a)cin>>hex>>w;
 for(auto &w:F.a)cin>>hex>>w;
 for(int l=1;l<512;l++)for(int i=0;i<256;i++)if(__builtin_parity(l&(i+256)))X[l].set(i);
 for(int l=0;l<256;l++){M[l]=C;for(int i=1;i<256;i*=2)if(i&l)M[l]=M[l]&X[i];}
 B p;
 for(int m=1;m<=4;m++){
  for(int i=0;i<256;i++)if(__builtin_popcount(i)<=m)p.add(M[i]);
  cout<<"deg "<<m<<" rank "<<p.rank<<" valid "<<p.test(F)<<" rem "<<p.rem(F).count()<<endl;
 }

 long n=0,y=0;
 for(int a=1;a<256;a++)for(int b=a+1;b<256;b++)if((b^a)>b)
 for(int c=b+1;c<256;c++)if((c^a)>c&&(c^b)>c&&(c^a^b)>c)
 for(int d=c+1;d<256;d++)if((d^a)>d&&(d^b)>d&&(d^a^b)>d&&(d^c)>d&&(d^c^a)>d&&(d^c^b)>d&&(d^c^a^b)>d)
 for(int e=d+1;e<256;e++)if((e^a)>e&&(e^b)>e&&(e^a^b)>e&&(e^c)>e&&(e^c^a)>e&&(e^c^b)>e&&(e^c^a^b)>e&&
 (e^d)>e&&(e^d^a)>e&&(e^d^b)>e&&(e^d^a^b)>e&&(e^d^c)>e&&(e^d^c^a)>e&&(e^d^c^b)>e&&(e^d^c^a^b)>e){
  n++;
  auto z=(X[a]&X[b]&X[c]&X[d]&X[e]&C)^F;
  if(p.test(z)){y++;cout<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<e<<endl;}
 }
 cout<<"planes "<<n<<" hits "<<y<<endl;
}
