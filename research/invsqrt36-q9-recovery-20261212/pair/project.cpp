// Read columns of 16,384 bits. Last TAIL are the designated cubic block.
#include <cstdio>
#include <vector>
#include <cstdint>
#include <algorithm>
#ifndef TAIL
#define TAIL 20
#endif
int main() {
    using word=std::uint64_t;
    constexpr int W=256,N=W*64;
    int n;
    if (std::scanf("%d",&n)!=1 || n<20 || n>N || std::getchar()!='\n') return 1;
    std::vector<word> a(W*N);
    std::vector<bool> seen(N);
    int rank=0; std::vector<word> tags(N);
    for(int i=0;i<n;i++) {
        alignas(64) word r[W];
        if(std::fread(r,sizeof(word),W,stdin)!=W) return 2;
        word tag=i>=n-TAIL?word(1)<<(i+TAIL-n):0;
        for(int j=W-1;j>=0;j--){
            bool stop=false;while(r[j]){
                int k=j*64+63-__builtin_clzll(r[j]);
                word *p=a.data()+W*k;
                if(!seen[k]){
                    seen[k]=true;
                    std::copy_n(r,j+1,p);
                    rank++;tags[k]=tag;tag=0;stop=true;break;
                }
                tag^=tags[k];
                for(int q=0;q<=j;q++) r[q]^=p[q];
            }
            if(stop)break;
        }
        if(tag)std::printf("%llu\n",(unsigned long long)tag);
        if(i==n-TAIL-1 || i==n-1)std::printf("%d\n",rank);
    }
}
