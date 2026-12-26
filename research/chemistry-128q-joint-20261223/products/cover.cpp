// Exact Boolean factorization on <= 256 coordinates. U contains 1.
// Find c in T outside A, then x,y in U vanishing on c whose union is ~c.
// Accordingly a=1+x and b=1+y produce c with exactly one AND.
#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std;
using W=uint64_t;
struct V {
 W v[4]={};
 V operator^(V b) const {V r;for(int i=0;i<4;i++)r.v[i]=v[i]^b.v[i];return r;}
 V operator&(V b) const {V r;for(int i=0;i<4;i++)r.v[i]=v[i]&b.v[i];return r;}
 int wt()const {int r=0;for(W a:v)r+=__builtin_popcountll(a);return r;}
 bool bit(int i)const{return v[i/64]>>(i%64)&1;}
 int pivot()const{for(int j=0;j<4;j++)if(v[j])return 64*j+__builtin_ctzll(v[j]);return -1;}
};
ostream &operator<<(ostream&o,V b){for(W t:b.v)o<<hex<<t<<" ";return o;}
struct Basis {
 V x[256],rep[256];
 bool add(V a,V b={}) {
    int p;
    while((p=a.pivot())>=0){
        if(!x[p].bit(p)){x[p]=a;rep[p]=b;return true;}
        a=a^x[p];b=b^rep[p];
    }
    return false;
 }
 bool outside(V a){
    int p;
    while((p=a.pivot())>=0){
      if(!x[p].bit(p))return true;
      a=a^x[p];
    }
    return false;
 }
};
mt19937_64 gen;
vector<V> U,T,A;
Basis prior;
V full;
int tests=0;
bool recover(const vector<V>&K,V miss,V c,V a){
 Basis piv;
 for(auto y:K)piv.add(y&miss,y);
 V b=full;
 int p;
 while((p=miss.pivot())>=0){
    if(!piv.x[p].bit(p))return false;
    miss=miss^piv.x[p];b=b^piv.rep[p];
 }
 assert((a&b^c).wt()==0);
 cout<<a<<b<<"\n";
 return true;
}
bool cover(V c){
 Basis piv;
 vector<V>K;
 for(V u:U){
    V z=u&c;
    int p;
    while((p=z.pivot())>=0&&piv.x[p].bit(p)){z=z^piv.x[p];u=u^piv.rep[p];}
    if(p<0)K.push_back(u);else{piv.x[p]=z;piv.rep[p]=u;}
 }
 // Run over a fresh affine slice of this kernel, visiting one new vector per Gray step.
 int d=K.size(); if(d<10)return false;
 V z=full^c;
 shuffle(K.begin(),K.end(),gen);
 for(auto t:K)if(gen()&1)z=z^t;
 unsigned int cap=1U<<min(d,25);
 tests++;
 for(unsigned int i=1;i<cap;i++){
    z=z^K[__builtin_ctz(i)];
    if(z.wt()<=d+7 && recover(K,z,c,z^c)){
        cerr<<"weight="<<dec<<c.wt()<<" k="<<d<<" trials="<<tests<<" last="<<i<<"\n";
        return true;
    }
 }
 return false;
}
int main(){
 int n,d,t,a; unsigned long long seed;
 cin>>n>>d>>t>>a>>seed;gen.seed(seed);
 for(int i=0;i<n;i++)full.v[i>>6]|=1ULL<<(i%64);
 auto read=[](int k){vector<V> r(k);for(auto &x:r)for(auto&z:x.v)cin>>hex>>z;return r;};
 U=read(d);T=read(t);A=read(a);
 assert(cin);
 for(auto x:A)prior.add(x);
 vector<int> pos(n);iota(pos.begin(),pos.end(),0);
 vector<V> best;
 for(int round=0;round<300;round++){
    best.clear();int w=999;
    for(int it=0;it<60;it++){
       auto L=T;shuffle(pos.begin(),pos.end(),gen);int i=0;
       for(auto p:pos){
         int j=i;while(j<t&&!L[j].bit(p))j++;
         if(j==t)continue;
         swap(L[i],L[j]);
         for(int h=0;h<t;h++)if(h!=i&&L[h].bit(p))L[h]=L[h]^L[i];
         if(++i==t)break;
       }
       assert(i==t);
       for(i=0;i<t;i++){
          auto test=[&](V x){
             if(x.wt()>=w||!prior.outside(x))return;
             w=x.wt();best.push_back(x);
          };
          test(L[i]);
          for(int j=0;j<i;j++)test(L[i]^L[j]);
       }
    }
    assert(!best.empty());
    if(cover(best.back()))return 0;
 }
 return 2;
}
