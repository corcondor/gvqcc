// CCZ factor filter, using the quotient by all quadratic functions.
// Original InvSqrt builder Syed Asad Ali. See NOTICE.
#include <array>
#include <iostream>
#include <vector>
#include <chrono>
using namespace std;
using l=unsigned long long;
constexpr int maxn=20;
template<int W> struct V{
 l a[W];
 int p()const{for(int j=W-1;j>=0;j--)if(a[j])return j*64+63-__builtin_clzll(a[j]);return -1;}
 void operator^=(const V&o){for(int j=0;j<W;j++)a[j]^=o.a[j];}
 void read(){for(auto&x:a)cin>>x;}
};
template<int W>void run(int n,int d){
 using T=V<W>;
 static T A[maxn][maxn][maxn],cols[maxn][maxn],R[64*W];T tar;tar.read();
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++){
  T a;a.read();A[i][j][k]=A[i][k][j]=A[j][i][k]=A[j][k][i]=A[k][i][j]=A[k][j][i]=a;
 }
 int v=0;vector<int> good;
 for(int code=1;code<(1<<n);code++){
  int bit=__builtin_ctz(code);v^=1<<bit;
  int absent=__builtin_ctz(v);
  bool used[64*W]={};
  for(int j=0;j<n;j++)for(int k=j+1;k<n;k++){
   cols[j][k]^=A[bit][j][k];
   if(j==absent||k==absent)continue;
   T t=cols[j][k];int p;
   while((p=t.p())>=0&&used[p])t^=R[p];
   if(p>=0)used[p]=true,R[p]=t;
  }
  T t=tar;int p;
  while((p=t.p())>=0&&used[p])t^=R[p];
  if(p<0)good.push_back(v);
 }
 cout<<"good "<<good.size()<<endl;
 if(getenv("DUMP_FACTORS")){for(int a:good)cout<<a<<" ";cout<<endl;return;} for(int a:good){
  T M[maxn][maxn]={};
  for(int i=a;i;i&=i-1)for(int j=0;j<n;j++)for(int k=0;k<n;k++)M[j][k]^=A[__builtin_ctz(i)][j][k];
  static unsigned int co[64*W];
  for(int b:good)if(a<b){
   bool used[64*W]={};
   for(int k=0;k<n;k++){
    T t={};for(int i=b;i;i&=i-1)t^=M[__builtin_ctz(i)][k];
    int p;unsigned c=1u<<k;while((p=t.p())>=0&&used[p])t^=R[p],c^=co[p];
    if(p>=0)used[p]=true,R[p]=t,co[p]=c;
   }
   T t=tar;int p;unsigned c=0;
   while((p=t.p())>=0&&used[p])t^=R[p],c^=co[p];
   if(p<0){cout<<"found "<<a<<" "<<b<<" "<<c<<endl;return;}
  }
 }
}
int main(){int n,d;cin>>n>>d;if(d<=64)run<1>(n,d);else if(d<=128)run<2>(n,d);else if(d<=192)run<3>(n,d);else if(d<=256)run<4>(n,d);else if(d<=320)run<5>(n,d);else if(d<=384)run<6>(n,d);else if(d<=448)run<7>(n,d);else run<8>(n,d);}
