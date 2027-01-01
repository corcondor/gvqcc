// Exhaust minimal 6,7,8 output dependencies and check the first nonlinear product.
// Input: one line per CCX with its output column and 12 packed columns on a 76x13 rectangle.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U=uint64_t;
using W=__uint128_t;
struct Pair{U s; int idx; bool operator<(const Pair&b)const{return s<b.s;}};
U out[128];W m[128][12];int n;
int rankhi(W *v,int count){
 W base[128]={}; int r=0;
 for(int i=0;i<count;i++){
  W a=v[i];
  while(a){int j=U(a)?__builtin_ctzll(U(a)):64+__builtin_ctzll(U(a>>64));
   if(!base[j]){base[j]=a;r++;break;}a^=base[j];}
 }
 return r;
}
W H[128][2];int R[128];int low[128][2];
int Lrank(int *a,int s){
 int b[12]={},r=0;
 for(int i=0;i<s;i++)for(int j=0;j<R[a[i]];j++){
  int v=low[a[i]][j];while(v){int p=__builtin_ctz(v);if(b[p])v^=b[p];else{b[p]=v;if(++r>=3)return r;break;}}
 }
 return r;
}
U total[9],minimal[9],pass[9],badhi[9],deficit[9],touched[9];
void check(int *a,int s){
 total[s]++;
 U v[8];for(int i=0;i<s;i++)v[i]=out[a[i]];
 int r=0;for(int i=0;i<s;i++){if(!v[i])continue;r++;U z=v[i]&-v[i];for(int j=i+1;j<s;j++)if(v[j]&z)v[j]^=v[i];}
 if(r!=s-1){deficit[s]++;return;}
 minimal[s]++;
 W high[16];int h=0;
 for(int i=0;i<s;i++)for(int j=0;j<R[a[i]];j++)high[h++]=H[a[i]][j];
 bool independent=rankhi(high,h)==h;
 if(!independent)badhi[s]++;
 // In the independent case a pair of rank <=2 is necessary, since the
 // rank is the dimension of the sum of the selected low spaces.
 for(int b=1;b<(1<<s);b++){
  int cnt=__builtin_popcount(b);if((cnt&1)||(independent&&cnt!=2))continue;
  int z[8],c=0;for(int j=b;j;j&=j-1)z[c++]=a[__builtin_ctz(j)];
  if(independent){if(Lrank(z,c)>2)continue;}
  else{
   W u[12]={};for(int i=0;i<c;i++)for(int j=0;j<12;j++)u[j]^=m[z[i]][j];
   if(rankhi(u,12)>2)continue;
  }
  pass[s]++;if(pass[s]<=2){cerr<<"survivor ";for(int j=0;j<s;j++)cerr<<a[j]<<",";cerr<<" mask="<<b<<endl;}return;
 }
}
int main(){
 cin>>n;assert(n<128&&n>0);
 for(int i=0;i<n;i++){
  cin>>out[i];
  for(int j=0;j<12;j++){
   U a,b;cin>>a>>b;W x=m[i][j]=a|(W(b)<<64);
   if(!x)continue;
   if(!R[i])H[i][R[i]++]=x;
   if(R[i]==1&&H[i][0]!=x)H[i][R[i]++]=x;
   int code=x==H[i][0]?1:x==H[i][1]?2:3;assert(((code&1?H[i][0]:0)^(code&2?H[i][1]:0))==x);
   for(int k=0;k<2;k++)if(code>>k&1)low[i][k]|=1<<j;
  }
  assert(R[i]>0);
 }
 vector<Pair> V[2];V[0].reserve(300000);V[1].reserve(8100000);
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++){
  U v=out[i]^out[j]^out[k];int x=(i<<16)|(j<<8)|k;
  V[0].push_back({v,x});for(int l=k+1;l<n;l++)V[1].push_back({v^out[l],(x<<8)|l});
 }
 for(auto &vec:V)sort(vec.begin(),vec.end());
 for(int s=6;s<=8;s++){
  auto &A=V[s/2-3], &B=V[(s+1)/2-3];size_t lo=0,hi=0;
  for(auto x:A){
   while(lo<B.size()&&B[lo].s<x.s)lo++;
   if(hi<lo)hi=lo;while(hi<B.size()&&B[hi].s==x.s)hi++;
   for(size_t j=lo;j<hi;j++){
    unsigned y=B[j].idx;
    if(unsigned(x.idx&255)>=(y>>(8*((s+1)/2-1))))continue;
    int a[8];for(int i=0;i<s/2;i++)a[i]=(x.idx>>(8*i))&255;
    for(int i=0;i<(s+1)/2;i++)a[s/2+i]=(y>>(8*i))&255;
    check(a,s);
   }
  }
  cout<<s<<" "<<total[s]<<" "<<minimal[s]<<" "<<deficit[s]<<" "<<badhi[s]<<" "<<pass[s]<<endl;
 }
}
