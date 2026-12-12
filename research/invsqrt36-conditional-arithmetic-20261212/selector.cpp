#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <algorithm>
using namespace std;
struct V{
 uint64_t a,b,c;
 V operator^(V x)const{return {a^x.a,b^x.b,c^x.c};}
 V operator&(V x)const{return {a&x.a,b&x.b,c&x.c};}
 int bit()const{return a?__builtin_ctzll(a):b?64+__builtin_ctzll(b):c?128+__builtin_ctzll(c):-1;}
 int wt()const{return __builtin_popcountll(a)+__builtin_popcountll(b)+__builtin_popcountll(c);}
 bool test(int i)const{return i<64?(a>>i&1):i<128?(b>>(i-64)&1):(c>>(i-128)&1);}
};
int n,r,x[195],f[195],xt[195];V D[4096],F;
int check(V u){
 int a[16]={};
 while(1){
  int i=u.bit();if(i<0)return 1;
  int v=xt[i];
  while(v>1){int k=31-__builtin_clz(v);if(!a[k]){a[k]=v;break;}v^=a[k];}
  if(v==1)return 0;
  if(i<64)u.a&=u.a-1;else if(i<128)u.b&=u.b-1;else u.c&=u.c-1;
 }
}
vector<V> Q;
bool quad(V m){
 V B[192]{};for(auto v:Q){v=v&m;for(;;){int k=v.bit();if(k<0)break;if(B[k].bit()<0){B[k]=v;break;}v=v^B[k];}}
 V v=F&m;for(;;){int k=v.bit();if(k<0)return true;if(B[k].bit()<0)return false;v=v^B[k];}
}
int main(){
 cin>>n>>r;int N=1<<n;V W{};
 for(int j=0;j<r;j++){
  cin>>x[j]>>f[j];xt[j]=2*(x[j]+N)+f[j];V t{};
  if(j<64)t.a=1ull<<j;else if(j<128)t.b=1ull<<(j-64);else t.c=1ull<<(j-128);
  W=W^t;if(f[j])F=F^t;
  for(int i=1;i<2*N;i++)if(__builtin_parity(i&(x[j]+N)))D[i]=D[i]^t;
 }
 for(int i=1;i<=N;i*=2)for(int j=i;j<=N;j*=2)Q.push_back(D[i]&D[j]);
 vector<vector<int>> match(2*N);
 vector<int>good;int ok=0;long long pairs=0;
 for(int i=1;i<N;i++){
  int cnt=0;
  for(int a:{i,i+N}){
   for(int j=1;j<N;j++)if(j!=i)for(int b:{j,j+N})if(check(D[a]&D[b]))match[a].push_back(b);
   if(!match[a].empty()||quad(D[a]))cnt++;
   pairs+=match[a].size();
  }
  if(cnt==2)good.push_back(i);
 }
 cerr<<"matches "<<pairs<<" linear factors "<<good.size()<<endl;

 // g=ab, selector v=g+L. F is affine where v=0, at most quadratic where v=1.
 // Choose i for a from the two-plane so neither side is quadratic.
 long candidates=0,hit=0,aff=0;
 for(int i:good){
  if(i==2||i==202)continue;
  for(int z:match[i])for(int h:match[N+i]){
   int j=(z^h)&(N-1);
   if(!j||j==i)continue;
   int other=i^j;
   if((j<i&&j!=2&&j!=202)||(other<i&&other!=2&&other!=202))continue;

   // canonical affine forms equal on the hyperplanes i, !i
   if((h^i)<h||(z^i)<z)continue;
   candidates++;
   V q=(D[i]&D[z])^(D[i+N]&D[h]);
   if(!check(q))continue;
   aff++;
   if(!quad(q^W))continue;
   hit++;
   cout<<"split "<<i<<" "<<z<<" "<<h<<" "<<q.wt()<<endl;
  }
 }
 cerr<<"candidates "<<candidates<<" affine "<<aff<<" also quadratic "<<hit<<endl;
 // selector L with no g. Only L=202 remains.
 int t=202;
 long n1=0,n2=0;
 vector<V> SP=Q;
 for(int i=1;i<N;i++)for(int j=i+1;j<N;j++){
  if((i^j)<j)continue;
  V g=D[i]&D[j];for(int k=0;k<r;k++)xt[k]^=g.test(k);int pass=check(W^D[t]);for(int k=0;k<r;k++)xt[k]^=g.test(k);
  if(!pass)continue;
  n1++;
  for(int k=1;k<=N;k*=2)Q.push_back(D[k]&g);
  if(quad(D[t])){n2++;cout<<"L "<<i<<" "<<j<<endl;}
  Q=SP;
 }
 cerr<<"selector 202 first "<<n1<<" possible "<<n2<<endl;
}
