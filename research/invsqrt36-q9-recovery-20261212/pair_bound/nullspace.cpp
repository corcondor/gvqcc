// Input: 16384-bit columns, in increasing order of degree. Output: null vectors.
#include <vector>
#include <cstdint>
#include <cstdio>
#include <cassert>
using U=uint64_t;
int main(){
 constexpr int n=16384,w=256;
 int m=0; if(scanf("%d",&m)!=1 || m>16384) return 2;
 getchar();
 int d=(m+63)/64;
 std::vector<U> P(n*(w+d)),R(w+d);
 std::vector<int> B(n);
 int rank=0;
 for(int c=0;c<m;c++){
  if(fread(R.data(),8,w,stdin)!=w)return 3;
  for(int j=0;j<d;j++)R[w+j]=0;
  R[w+c/64]=U(1)<<(c%64);
  bool kept=false;
  for(int j=w-1;j>=0&&!kept;j--){
   while(R[j]){
    int k=j*64+63-__builtin_clzll(R[j]);
    U *a=&P[k*(w+d)];
    if(!B[k]){
     B[k]=1;rank++;kept=true;
     for(int i=0;i<w+d;i++)a[i]=R[i];
     break;
    }
    for(int i=0;i<=j;i++)R[i]^=a[i];
    for(int i=w;i<=w+c/64;i++)R[i]^=a[i];
   }
  }
  if(!kept)fwrite(&R[w],8,d,stdout);
 }
}
