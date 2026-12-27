#include <cstdio>
#include <cstdint>
#include <vector>
#include <array>
#include <cstdlib>
#include <chrono>
using namespace std;
using M=array<uint16_t,15>;
int rank2(M a,int best){
 uint16_t live=32767;int r=0;
 while(live){int i=__builtin_ctz(live);unsigned js=a[i]&live;live^=1u<<i;if(!js)continue;int j=__builtin_ctz(js);live^=1u<<j;r+=2;if(r>=best)return r;
 for(unsigned s=live;s;s&=s-1){int k=__builtin_ctz(s);unsigned x=a[k];if(x>>i&1)a[k]^=a[j];if(x>>j&1)a[k]^=a[i];}
 }return r;
}
int main(int argc,char**argv){int n,k;if(scanf("%d%d",&n,&k)!=2)return 1;vector<M>ker(k),tar(n);for(auto&m:ker)for(auto&x:m){unsigned z;scanf("%u",&z);x=z;}for(auto&m:tar)for(auto&x:m){unsigned z;scanf("%u",&z);x=z;}
 int bits=argc>1?atoi(argv[1]):k;if(bits>k)bits=k;unsigned count=1u<<bits;
 int begin=argc>2?atoi(argv[2]):0,end=argc>3?atoi(argv[3]):n;unsigned long long total=0;int sum=0;
 for(int t=begin;t<end;t++){M best=tar[t],m=tar[t];int br=rank2(best,16),old=br;unsigned bm=0;auto start=chrono::steady_clock::now();
 if(br>2)for(unsigned h=0;h<count;h++){if(h){int bit=__builtin_ctz(h);for(int i=0;i<15;i++)m[i]^=ker[bit][i];}int r=rank2(m,br);total++;if(r<br){br=r;best=m;bm=h^(h>>1);if(!br)break;}}
 sum+=br/2;printf("%d %d %d %u",t,old,br,bm);for(auto x:best)printf(" %u",x);printf("\n");fflush(stdout);fprintf(stderr,"target %d rank %d -> %d sum %d seconds %.3f\n",t,old,br,sum,chrono::duration<double>(chrono::steady_clock::now()-start).count());}
 fprintf(stderr,"TOTAL %llu costs %d\n",total,sum);
}
