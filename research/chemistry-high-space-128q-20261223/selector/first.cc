// For each y in a short basis test membership of (e+x)y in the projected target.
// The last column is e*y, the first columns span all x*y. Enumeration in Gray order.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
struct V {
    array<uint64_t,4> x{};
    V& operator^=(const V& a) {for(int i=0;i<4;i++)x[i]^=a.x[i];return *this;}
    int pivot()const{
        for(int i=0;i<4;i++)if(x[i])return i*64+__builtin_ctzll(x[i]);
        return -1;
    }
};
int main(){
    int n,m,d;cin>>n>>m>>d;assert(n<25&&m<100);
    vector<vector<V>> directions(n,vector<V>(m+1));
    for(auto &dir:directions)for(auto &v:dir)for(auto&word:v.x)cin>>word;
    vector<V> sum(m+1);
    unsigned code=0;
    V echelon[256];int hit[256]={};
    for(unsigned step=1;step<(1U<<n);step++){
        int t=__builtin_ctz(step);code^=1U<<t;
        for(int j=0;j<=m;j++)sum[j]^=directions[t][j];
        if((code>>d)==0)continue;
        for(int j=0;j<=m;j++){
            V cur=sum[j];
            while(true){
                int p=cur.pivot();
                if(p<0){if(j==m)cout<<code<<"\n";break;}
                if(hit[p]!=(int)step){hit[p]=step;echelon[p]=cur;break;}
                cur^=echelon[p];
            }
        }
    }
}
