// Exact local Boolean synthesis for the L23875 InvSqrt boundary.
// Original circuit builder Syed Asad Ali. See NOTICE. Build with g++ -O3 -std=c++17.
#include <bits/stdc++.h>
using namespace std;
using U=__uint128_t;
using H=uint64_t;
int hi(U x){return (x>>64)?127-__builtin_clzll(x>>64):63-__builtin_clzll(x);}
struct Basis{
    U a[128]={};
    U reduce(U x) const {while(x && a[hi(x)])x^=a[hi(x)];return x;}
    void add(U x){x=reduce(x);if(x)a[hi(x)]=x;}
    int rank() const {return count_if(a,a+128,[](U v){return v!=0;});}
};
// Quotient by a fixed column span. Full reduction, then pack non-pivot bits.
struct Projection{
    H table[16][256]={};
    Projection(const Basis& b,U M){
        H image[128]={};int n=0;
        for(int i=0;i<128;i++)if(M>>i&1){
            if(!b.a[i]){assert(n<64);image[i]=H(1)<<n++;}
            else for(U t=b.a[i]^(U(1)<<i);t;t^=U(1)<<hi(t))image[i]^=image[hi(t)];
        }
        for(int j=0;j<16;j++)for(int k=1;k<256;k++)
            table[j][k]=table[j][k&(k-1)]^image[8*j+__builtin_ctz(k)];
    }
    H operator()(U x) const {H t=0;for(int j=0;j<16;j++,x>>=8)t^=table[j][int(x&255)];return t;}
};
U M=U(0xcff0fcf0ff0f0fffULL)<<64|0xfff0ffffff0f0f00ULL;
U v[8]={},L[256]={},F,A,late;
Basis cubic;
void prepare(){
    for(int j=0;j<7;j++)for(int i=0;i<128;i++)if((i>>j)&1)v[j]|=(U(1)<<i)&M;
    auto &[r,y,p,s,a,c,d,aa]=v;
    A=aa=a&(M^p^s);c^=M^A;d^=M^A;
    U b=(r^A^M)&(s^A^M),h=((r^s^d)&(c^d))^d;
    F=(y&(M^A^b^h))^(b&h);late=(c&d&(A^p))^(A&(M^y));
    for(int i=1;i<256;i++)L[i]=L[i&(i-1)]^v[__builtin_ctz(i)];
    vector<U> V(v,v+8);V.push_back(M);
    for(auto i:V)for(auto j:V)for(auto k:V)cubic.add(i&j&k);
    cout<<"rank cubic = "<<cubic.rank()<<", F outside = "<<bool(cubic.reduce(F))<<"\n";
    assert(cubic.rank()==68 && cubic.reduce(F));
}
