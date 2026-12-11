#include <algorithm>
#include <cstdint>
#include <numeric>
#include <random>
#include <vector>
using U = uint64_t;
// Hash first, resolve positives via the exact table. Linear probing, zero sentinel.
struct Table {
    std::vector<U> data;
    Table():data(1<<21,0){}
    size_t hash(U v) {return ((v*11400714819323198485ULL)>>43);}
    void add(U v){auto i=hash(v); while(data[i] && data[i]!=v+1)i=(i+1)&(data.size()-1);data[i]=v+1;}
    bool has(U v){auto i=hash(v);while(data[i]){if(data[i]==v+1)return true; i=(i+1)&(data.size()-1);}return false;}
};
extern "C" int grow(U* p, int n, U* ban, int m, int maxb, int seed, int trials, int *res, int keep) {
    Table tab;
    for(int i=0;i<m;i++)tab.add(ban[i]);
    for(int i=0;i<n;i++)tab.add(p[i]);
    std::vector<int> order(n), mark(n);
    std::iota(order.begin(),order.end(),0);
    std::vector<U> hull(1<<18);
    std::mt19937 rng(seed);
    int found=0,best=0;
    for(int trial=0;trial<trials;trial++){
        std::shuffle(order.begin(),order.end(),rng);
        std::fill(mark.begin(),mark.end(),-1);
        int total=0;
        for(int block=0;block<maxb && total<n;block++){
            int len=0;
            for(auto idx:order){
                if(mark[idx]>=0)continue;
                U v=p[idx];
                if(!len){hull[len++]=v;}
                else{
                    U offset=v^hull[0];
                    bool ok=true;
                    for(int j=1;j<len;j++)if(tab.has(hull[j]^offset)){ok=false;break;}
                    if(!ok)continue;
                    for(int j=0;j<len;j++)hull[len+j]=hull[j]^offset;
                    len*=2;
                }
                mark[idx]=block;total++;
                if(len==(1<<18))break;
            }
        }
        best=std::max(total,best);
        if(total==n){
            std::copy(mark.begin(),mark.end(),res+found*n);
            if(++found==keep)break;
        }
    }
    return found?found:-best;
}
