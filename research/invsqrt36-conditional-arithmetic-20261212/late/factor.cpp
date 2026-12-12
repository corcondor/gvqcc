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
 for(int a:good)for(int b:good)if(a<b)for(int c:good)if(b<c){
  T t=tar;
  for(int i=a;i;i&=i-1)for(int j=b;j;j&=j-1)for(int k=c;k;k&=k-1)
   t^=A[__builtin_ctz(i)][__builtin_ctz(j)][__builtin_ctz(k)];
  if(t.p()<0){cout<<"found "<<a<<" "<<b<<" "<<c<<endl;return;}
 }
}
int main(){int n,d;cin>>n>>d;if(d<=192)run<3>(n,d);else if(d<=256)run<4>(n,d);else run<8>(n,d);}
