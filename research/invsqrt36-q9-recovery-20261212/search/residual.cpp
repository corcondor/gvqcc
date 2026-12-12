#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
const __uint128_t F=(__uint128_t(0x5fa07e85e85e0785ULL)<<64)|0xe1e1e1871c719cccULL;
struct G{
 U row[64]={};
 void add(U v){while(v){int k=63-__builtin_clzll(v);if(!row[k]){row[k]=v;break;}v^=row[k];}}
 U red(U v)const{U r=0;while(v){int k=63-__builtin_clzll(v);if(row[k])v^=row[k];else{U m=1ULL<<k;r|=m;v^=m;}}return r;}
};
struct Key{U v;int a,b,next;};
int head[1<<20];Key keys[700000];int n;
int hash1(U v){return (v*0x9e3779b97f4a7c15ULL)>>44;}
template<class Fun>void pairs(Fun t){
 for(int i=1;i<1024;++i)for(int j=2<<(31-__builtin_clz(i));j<2048;j++)if(!(j&(1<<(31-__builtin_clz(i)))))t(i,j);
}
int main(){
 int d;int idx=0;U A[11];
 for(int i=0;i<6;i++){A[i]=0;for(int j=0;j<64;j++)A[i]|=U(j>>i&1)<<j;}
 while(cin>>d){
  ++idx;for(int i=6;i<11;i++)cin>>A[i];
  int k=31-__builtin_clz(d);U target=0,delta=0;
  for(int j=0;j<64;j++){int x=j+(j&~((1<<k)-1));target|=U(F>>x&1)<<j;delta|=U((F>>x^F>>(x^d))&1)<<j;}
  G B;B.add(-1);for(U v:A)B.add(v);
  assert(!B.red(delta));
  for(U v:A)B.add(v&delta);
  G W=B;for(auto u:A)for(auto v:A)W.add(u&v);if(W.red(target)) continue; cerr<<"hit "<<idx<<" "<<d<<endl;

  U red[11][2048]={};
  for(int i=0;i<11;i++){U r[11];for(int j=0;j<11;j++)r[j]=B.red(A[i]&A[j]);
   for(int j=1;j<2048;j++)red[i][j]=red[i][j&(j-1)]^r[__builtin_ctz(j)];}
  U z=B.red(target);n=0;memset(head,0,sizeof(head));
  auto output=[&](int a,int b,int c,int e,int type){
   cout<<d;for(int i=6;i<11;i++)cout<<" "<<A[i];cout<<" "<<a<<" "<<b<<" "<<c<<" "<<e<<" "<<type<<"\n";
  };
  // canonical representatives of two-planes
  pairs([&](int i,int j){
   U r=0;for(int t=i;t;t&=t-1)r^=red[__builtin_ctz(t)][j];
   for(int id=head[hash1(z^r)];id;id=keys[id].next)if(keys[id].v==(z^r))output(keys[id].a,keys[id].b,i,j,0);
   int h=hash1(r);keys[++n]={r,i,j,head[h]};head[h]=n;
  });
  cout.flush();if(idx%50==0)cerr<<idx<<" processed\n";
 }
}
