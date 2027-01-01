// Search for two further row dependencies on a 74 x 81 residual.
// The first two rows have already been set to zero. Each of the three
// 27-column blocks may independently add any of the same 22 matrices.
#include <cstdint>
#include <iostream>
#include <array>
#include <algorithm>
using u=uint32_t;
using big=__uint128_t;
using Row=std::array<u,25>;
Row a[74];

bool deficient(u *answer){
    big tab[81]={};
    int count=0;
    for(int i=0;i<74;i++){
        big v=0;
        for(int j=0;j<3;j++){
            u col=a[i][22+j];
            for(u z=answer[j];z;z&=z-1)col^=a[i][__builtin_ctz(z)];
            v=(v<<27)|col;
        }
        while (v){
            int k=(uint64_t(v)!=0)?__builtin_ctzll(uint64_t(v)):64+__builtin_ctzll(uint64_t(v>>64));
            if(!tab[k]){tab[k]=v;count++;break;}
            v^=tab[k];
        }
        if(count>72)return false;
    }
    return true;
}

bool candidates(const Row &s,u *out){
    // Three RHS share a single table.  A dependent system is skipped.
    u piv[27]={},ev[27]={};
    for(int i=0;i<22;i++){
        u v=s[i],z=1u<<i;
        while(v){
            int k=__builtin_ctz(v);
            if(!piv[k]){piv[k]=v;ev[k]=z;break;}
            v^=piv[k];z^=ev[k];
        }
        if(!v)return false;
    }
    for(int j=0;j<3;j++){
        u v=s[22+j],z=0;
        while(v){
            int k=__builtin_ctz(v);
            if(!piv[k])return false;
            v^=piv[k];z^=ev[k];
        }
        out[j]=z;
    }
    return true;
}
int main(int argc,char **argv){
    for(auto &r:a)for(auto &v:r)if(!(std::cin>>v))return 2;
    Row sum=a[73];
    u out[3]={};
    u limit=argc>1?std::stoul(argv[1]):12000000;
    for(u i=1;i<=limit;i++){
        const Row& mask=a[__builtin_ctz(i)];
        for(int j=0;j<25;j++)sum[j]^=mask[j];
        if(candidates(sum,out)&&deficient(out)){
            std::cout<<i<<" "<<out[0]<<" "<<out[1]<<" "<<out[2]<<'\n';
            return 0;
        }
    }
    return 1;
}
