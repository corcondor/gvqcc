// Produce a parity witness annihilating all multilinear cubics, degree <=3.
// Header: int32 n (multiple of 64), int32 number of wires.
// Then n-bit truth tables for 1, wires and target, LSB first.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <algorithm>
using Word = uint64_t;
using Vec = std::vector<Word>;
int main() {
 int n,d; assert(fread(&n,4,1,stdin)&&fread(&d,4,1,stdin));assert(n%64==0);
 int l=n/64;
 std::vector<Vec> A(d+2,Vec(l));
 for(auto &row:A) assert(fread(row.data(),8,l,stdin)==(size_t)l);
 std::vector<Vec> B(n);
 auto reduce=[&](Vec &v)->int{
   for(int j=0;j<l;j++){
     while(v[j]){
       int p=j*64+__builtin_ctzll(v[j]);if(B[p].empty())return p;
       auto &w=B[p];for (int k=j;k<l;k++)v[k]^=w[k];
     }
   }
   return -1;
 };
 Vec v(l);int rank=0;
 for(int i=0;i<=d;i++)for(int j=i;j<=d;j++)for(int k=j;k<=d;k++){
  if((i==j&&i>0)||(j==k&&j>0))continue;
  for(int r=0;r<l;r++)v[r]=A[i][r]&A[j][r]&A[k][r];
  int t=reduce(v);
  if(t>=0){B[t]=v;rank++;}
 }
 v=A.back();
 int z=reduce(v);
 printf("%d %d\n",rank,z);
 if(z<0)return 0;
 Vec p(l);p[z/64]|=1ull<<(z%64);
 for(int i=z-1;i>=0;i--)if(!B[i].empty()){
   Word w=0;for(int j=i/64;j<=z/64;j++)w^=B[i][j]&p[j];
   if(__builtin_parityll(w))p[i/64]|=1ull<<(i%64);
 }
 for(int j=0;j<n;j++)if((p[j/64]>>(j%64))&1)printf(" %d",j);
 puts("");
}
