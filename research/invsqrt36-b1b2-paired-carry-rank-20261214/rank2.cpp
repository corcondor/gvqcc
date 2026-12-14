// Enumerate rank 0/2 alternating-matrix representatives in each affine coset.
#include <cstdio>
#include <cstdint>
#include <vector>
int main(){
  int n,k,caseid=0;
  while(std::scanf("%d %d",&n,&k)==2){
    if(n<=0||n>31||k<0||k>30)return 1;
    std::vector<uint32_t>a(n);
    std::vector<std::vector<uint32_t>>v(k,std::vector<uint32_t>(n));
    for(auto&x:a)if(std::scanf("%u",&x)!=1)return 2;
    for(auto&w:v)for(auto&x:w)if(std::scanf("%u",&x)!=1)return 2;
    uint32_t z=0;unsigned rank0=0,rank2=0;
    for(uint32_t t=0;t<(1u<<k);t++){
      if(t){unsigned p=__builtin_ctz(t);for(int j=0;j<n;j++)a[j]^=v[p][j];z^=1u<<p;}
      int i=0;while(i<n&&!a[i])i++;
      if(i==n){++rank0;continue;}
      int j=__builtin_ctz(a[i]);uint32_t x=a[i],y=a[j];bool ok=true;
      for(auto row:a)if(row&&row!=x&&row!=y&&row!=(x^y)){ok=false;break;}
      if(ok){++rank2;std::printf("rank2 representative %u\n",z);}
    }
    std::printf("case %d tested %u rank0 %u rank2 %u\n",++caseid,1u<<k,rank0,rank2);
  }
}