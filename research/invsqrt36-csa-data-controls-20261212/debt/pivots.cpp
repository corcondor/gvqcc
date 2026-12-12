#include <algorithm>
#include <cstdio>
#include <cstdint>
#include <cstring>
using namespace std;
using u=uint64_t;
constexpr int N=32768,L=N/64,M=6040,K=95;
struct Row{u y[L],x[K];};
alignas(64) u var[34][L];Row R[M];int used[N];int n=0,r=0;
void test(int i,int j,int k){
 Row &a=R[r];memset(a.x,0,sizeof a.x);a.x[n/64]=u(1)<<(n%64);n++;
 for(int l=0;l<L;++l)a.y[l]=var[i][l]&var[j][l]&var[k][l];
 for(int m=0;m<L;m++){
  while(a.y[m]){
   int p=64*m+__builtin_ctzll(a.y[m]);if(!used[p]){used[p]=++r;return;}
   Row &b=R[used[p]-1];
   for(int l=m;l<L;l++)a.y[l]^=b.y[l];
   for(int l=0;l<K;l++)a.x[l]^=b.x[l];
  }
 }
 fwrite(a.x,sizeof(u),K,stdout);
}
int main(){
 if(fread(var,1,sizeof var,stdin)!=sizeof var)return 1;
 for(int i=0;i<34;i++)test(0,0,i);
 for(int i=1;i<34;i++)for(int j=i+1;j<34;j++)test(0,i,j);
 for(int i=1;i<34;i++)for(int j=i+1;j<34;j++)for(int k=j+1;k<34;k++)test(i,j,k);
 fprintf(stderr,"rank %d/%d\n",r,n);
}
