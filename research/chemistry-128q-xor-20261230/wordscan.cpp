// Exact GF(2) screening for products using incoming ANGLE data.
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <vector>
using U=uint64_t;
using V=std::array<U,5>;
struct E {
    V p[320]; bool has[320]={}; int rank=0;
    bool put(V a){
        for(int j=4;j>=0;--j)while(a[j]){
            int h=j*64+63-__builtin_clzll(a[j]);
            if(!has[h]){has[h]=true;p[h]=a;++rank;return true;}
            for(int k=0;k<5;++k)a[k]^=p[h][k];
        }
        return false;
    }
};
constexpr int N=1219;
struct Data {
    V g[N];unsigned w[N],d[N];int n;
    // Can W_a agree with an element of G on the selected rows?
    bool fit(unsigned a,unsigned b) const{
        E e;
        for(int j=0;j<N;++j) if(!__builtin_parity(d[j]&a) && (!b || __builtin_parity(d[j]&b))){
            V v=g[j];v[0]|=__builtin_parity(w[j]&a);
            e.put(v);
            if(e.has[0])return false;
        }
        return true;
    }
    int one(unsigned a)const{
        E e;
        for(int j=0;j<N;++j){
            V v=__builtin_parity(d[j]&a)?g[j]:V{};
            v[0]|=d[j];e.put(v);
            if(e.rank==n+28)break;
        }
        if(e.rank<n+28)return 1;
        return fit(a,0)?2:0;
    }
    int two(unsigned a,unsigned b)const{
        if(!fit(a,b))return 0;
        if(!fit(b,a))return 1;
        if(!fit(a^b,a))return 2;
        return 3;
    }
};
int main(){
    Data t;
    int m;
    if(scanf("%d%d",&t.n,&m)!=2||t.n>290||m<0)return 1;
    for(int i=0;i<N;++i){
        unsigned long long q[5];
        if(scanf("%x%x%llx%llx%llx%llx%llx",&t.w[i],&t.d[i],q,q+1,q+2,q+3,q+4)!=7||(q[0]&((1u<<30)-1)))return 2;
        std::copy(q,q+5,t.g[i].begin());
    }
    std::vector<unsigned>a(m),b(m);
    std::vector<int>r(m);
    for(int i=0;i<m;++i)if(scanf("%x%x",&a[i],&b[i])!=2)return 3;
    #pragma omp parallel for schedule(dynamic,64)
    for(int i=0;i<m;++i)r[i]=b[i]?t.two(a[i],b[i]):t.one(a[i]);
    for(auto v:r)putchar('0'+v);
    puts("");
}
