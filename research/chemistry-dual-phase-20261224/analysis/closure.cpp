// Enumerate extensions of the fixed 38-gate tail enabling triangular HMR.
// Input produced by closure_input.py. Keep no external files or state.
#include <cstdio>
#include <cstdint>
#include <array>
#include <algorithm>
#include <unordered_set>
#include <vector>
#include <cassert>
using namespace std;
using word=uint64_t;
struct Row {
    word v[20]{};
    Row& operator^=(const Row& b){ for(int i=0;i<20;i++)v[i]^=b.v[i];return *this; }
    Row operator&(const Row& b)const{Row r;for(int i=0;i<20;i++)r.v[i]=v[i]&b.v[i];return r;}
    int pivot()const{for(int j=19;j>=0;--j)if(v[j])return 64*j+63-__builtin_clzll(v[j]);return -1;}
    bool bit(int j)const{return (v[j/64]>>(j%64))&1;}
};
struct Basis {
    Row V[400],label[400];
    int where[1280]={},n=0;
    bool insert(Row v,Row& l){
        int p;
        while((p=v.pivot())>=0){
            int j=where[p]-1;
            if(j<0){where[p]=n+1;V[n]=v;label[n]=l;++n;assert(n<400);return true;}
            v^=V[j];l^=label[j];
        }
        return false;
    }
    void reset(const Basis& b){
        n=b.n;
        copy(b.where,b.where+1280,where);
        copy(b.V,b.V+n,V);
        copy(b.label,b.label+n,label);
    }
};
Basis vBase,gBase;
vector<Row> gRows,fix;
using Key=array<word,4>;
struct Hash {size_t operator()(const Key&k)const{size_t h=0;for(auto x:k)h=h*1000000007ULL+x;return h;}};
struct Node{Key k{}; array<Row,4> ext;};
static word proj(const Row&x) {
    Row y=x,label;
    while(y.pivot()>=0){
        int j=gBase.where[y.pivot()]-1;assert(j>=0);y^=gBase.V[j];label^=gBase.label[j];
    }
    return label.v[0];
}
Key extend(Key k,word x,int level){
    for(int j=0;j<level;++j)if(x&(k[j]&-k[j]))x^=k[j];
    assert(x);
    for(int j=0;j<level;++j)if(k[j]&(x&-x))k[j]^=x;
    k[level]=x;
    sort(k.begin(),k.end(),[](word a,word b){return ((a&-a)-1)<((b&-b)-1);});
    return k;
}
int evaluate(const Node& state,int lev,vector<Row>&cand){
    static thread_local Basis d,chosen,big;
    d.reset(vBase);
    fill(chosen.where,chosen.where+1280,0);chosen.n=0;
    vector<Row> F=fix;
    for(auto x:fix){Row l;chosen.insert(x,l);}
    for(int i=0;i<lev;++i){auto x=state.ext[i];Row l=x;d.insert(x,l);}
    for(int i=0;i<int(F.size());++i)for(int j=0;j<i;++j){
        Row l,zero;
        if(!d.insert(F[i]&F[j],l)&&chosen.insert(l,zero))F.push_back(l);
    }
    if(lev<4){
        big.reset(gBase);
        for(int i=0;i<big.n;i++)big.label[i]=Row{};
        for(int i=0;i<int(F.size());++i)for(int j=0;j<i;++j){
            Row x=F[i]&F[j],l=x,zero;
            if(!big.insert(x,l)&&chosen.insert(l,zero))cand.push_back(l);
        }
    }
    return F.size();
}
int main(){
    int nf,nv,ng;assert(scanf("%d%d%d",&nf,&nv,&ng)==3);
    for(int i=0;i<ng;i++){
        Row x;for(auto &w:x.v){unsigned long long z;assert(scanf("%llx",&z)==1);w=z;}
        if(i<nf)fix.push_back(x);
        if(i<nv){Row l=x;assert(vBase.insert(x,l));}
        Row l;
        if(i>=nv)l.v[0]=1ULL<<(i-nv);
        assert(gBase.insert(x,l));
    }
    vector<Node>w(1);
    for(int level=0;level<=4;level++){
        vector<Node>nxt;unordered_set<Key,Hash> seen;
        int mx=0;
        #pragma omp parallel for num_threads(2) reduction(max:mx) if(level==4)
        for(size_t t=0;t<w.size();t++){
            auto &state=w[t];
            vector<Row> c;
            mx=max(mx,evaluate(state,level,c));
            if(level==4)continue;
            vector<word> u;
            for(auto x:c)u.push_back(proj(x));
            word m=0;
            Row x;
            for(int i=1;i<(1<<c.size());i++){
                int bit=__builtin_ctz(i);
                m^=u[bit];x^=c[bit];
                Key k=extend(state.k,m,level);
                if(seen.insert(k).second){Node z=state;z.k=k;z.ext[level]=x;nxt.push_back(z);}
            }
        }
        printf("%d %zu %d\n",level,w.size(),mx);fflush(stdout);w.swap(nxt);
    }
}
