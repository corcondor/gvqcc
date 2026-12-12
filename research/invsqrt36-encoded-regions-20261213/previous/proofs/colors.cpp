#include <vector>
#include <cstdint>
#include <algorithm>
#include <cassert>
using namespace std;
constexpr int N=1<<16;
using Row=vector<uint16_t>;
using Table=vector<vector<Row>>;
// Presence of pairs with prescribed XOR displacement in the 16 core bits.
// All 16-bit differences are scanned. A fully saturated table can stop early.
static void clique(const Table &A,const vector<pair<int,int>>&ord,int d,uint8_t* ok,int a,int b){
 vector<uint8_t> used(N,0);
 int step=0;
 for(auto [w,u]:ord){
  const auto &x=A[u],&y=A[u^d];
  for(uint16_t s:x[a]) for(uint16_t t:y[b])used[s^t]=1;
  if(d&&a!=b)for(uint16_t s:x[b])for(uint16_t t:y[a])used[s^t]=1;
  step++;
  if((step<=3 || (step%4==0))&&find(used.begin(),used.end(),0)==used.end())return;
 }
 for(int k=0;k<N;k++)ok[k]&=used[k];
}
static void trial(const Table&A,const vector<int>&h,int d,uint8_t*out,int *stats){
 vector<pair<int,int>> ord;
 for(int u=0;u<1024;u++)if(u<=(u^d)&&min(h[u],h[u^d])>0)ord.push_back({-min(h[u],h[u^d]),u});
 sort(ord.begin(),ord.end());
 vector<uint8_t>base(N,1),ext(N,0),row(N);
 clique(A,ord,d,base.data(),0,0);
 for(int i=0;i<32;i++)for(int j=i+1;j<32;j++)clique(A,ord,d,base.data(),i,j);
 stats[0]=count(base.begin(),base.end(),0);
 int i=32;
 for(;i<48;i++){
  row=base;
  for(int j=0;j<32;j++)clique(A,ord,d,row.data(),i,j);
  for(int e=0;e<N;e++)ext[e]|=row[e];
  if(ext==base)break;
 }
 stats[1]=min(16,i-31);
 for(int k=0;k<N;k++)out[k]=!ext[k];
}
extern "C" void color(int n,const int* v,const int *q,const int *t,int m,const int *ds,uint8_t*left,int*stats){
 Table A(1024,vector<Row>(48));vector<int>h(1024,0);
 for(int i=0;i<n;i++){
  int r=q[i]&7;if(r>=3)continue;
  int u=t[i];assert(0<=u&&u<1024&&v[i]>=0&&v[i]<N);
  A[u][16*r+(q[i]>>3)].push_back(uint16_t(v[i]));h[u]++;
 }
 #pragma omp parallel for schedule(dynamic)
 for(int j=0;j<m;j++)trial(A,h,ds[j],left+j*N,stats+2*j);
}
