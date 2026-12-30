// Meet in the middle for any dependency using at most 8 product positions.
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using U = std::uint64_t;
using namespace std;
constexpr int MAXN=128;
constexpr int K=8;
struct Atom {int group; U value;};
vector<Atom> candidates[MAXN+1][K];
vector<U> blocks[256];
vector<U> atoms[MAXN];
int n;

inline void put(U v) {
    // All entries have their lowest three bits zero. Pack by next byte.
    blocks[(v>>3)&255].push_back(v>>11);
}
template<int r> void enumerate(int start,U acc){
    if ((acc & 7)==0) put(acc);
    if constexpr (r==1) {
        for (auto a:candidates[start][acc & 7]) put(acc^a.value);
    } else {
        for (int i=start;i<n;++i) for(auto z:atoms[i]) enumerate<r-1>(i+1,acc^z);
    }
}
int main() {
    if(!(cin>>n) || n<1 || n>MAXN)return 2;
    for (int i=0;i<n;++i){
        int m;
        if(!(cin>>m) || (m!=1 && m!=3))return 2;
        for (int j=0;j<m;++j){
            U x;if(!(cin>>x))return 2;
            atoms[i].push_back(x);
            for (int k=0;k<=i;k++) candidates[k][x&7].push_back({i,x});
        }
        if (m==3 && (atoms[i][0]^atoms[i][1])!=atoms[i][2])return 2;
    }
    for(auto &v:blocks)v.reserve(420000);
    enumerate<4>(0,0);
    size_t count=0;
    for(auto &v:blocks){
        count+=v.size();
        size_t sz=1;while(sz<v.size()*2)sz*=2;
        vector<U> table(sz,~U(0));
        for (U x:v){
            size_t i=x&(sz-1);
            while (table[i]!=~U(0)){
                if(table[i]==x){cerr<<"collision: bound not certified\n";return 1;}
                i=(i+1)&(sz-1);
            }
            table[i]=x;
        }
    }
    cout<<count<<'\n';
}
