// Input is 38 little-endian columns of 8192 Boolean witness values.
// InvSqrt original builder Syed Asad Ali. See NOTICE.
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
constexpr int n=128;
using m=uint64_t;
struct G{m a[n];};
int R=0;
G M[n*64],x[37],target;
bool active[n*64];
bool add(G v){
 for(int j=n-1;j>=0;j--){
  while(v.a[j]){
   int k=64*j+63-__builtin_clzll(v.a[j]);
   if(!active[k]){active[k]=1;M[k]=v;R++;return 1;}
   for(int i=0;i<=j;i++)v.a[i]^=M[k].a[i];
  }
 }
 return 0;
}
int main(){
 cin.read((char*)x,sizeof(x));cin.read((char*)&target,sizeof(target));
 for(int i=0;i<37;i++)for(int j=0;j<=i;j++)for(int k=0;k<=j;k++){
 G v;
 for(int a=0;a<n;a++)v.a[a]=x[i].a[a]&x[j].a[a]&x[k].a[a];
 add(v);
 }
 cout<<R<<" ";add(target);cout<<R<<endl;
}
