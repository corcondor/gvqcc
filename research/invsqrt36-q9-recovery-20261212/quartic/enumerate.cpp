// Test all rank-four spaces over GF(2). Values are packed truth columns.
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using Word = uint64_t;
using V = array<Word,4>;
V table[32][256], basis[256];
V read_vector() {
    V value{};
    for (auto &x : value) cin >> x;
    return value;
}
V operator^(V x, const V &y) {
    for (int i=0;i<4;i++) x[i]^=y[i];
    return x;
}
V operator&(V x, const V &y) {
    for (int i=0;i<4;i++) x[i]&=y[i];
    return x;
}
V quotient(const V &x) {
    V value{};
    for (int i=0;i<4;i++) {
        Word w=x[i];
        for (int j=0;j<8;j++,w>>=8) value=value^table[8*i+j][w&255];
    }
    return value;
}
int main() {
    int k,n;
    if (!(cin>>k>>n) || k<4 || k>10 || n<1 || n>256) return 1;
    V target=read_vector();
    vector<V> x(1<<k);
    for (auto &v : x) v=read_vector();
    for (int i=0;i<n;i++) basis[i]=read_vector();
    if (!cin) return 2;
    for (int i=0;i<32;i++) for (int j=1;j<256;j++)
        table[i][j]=table[i][j&(j-1)]^basis[8*i+__builtin_ctz(j)];
    Word count=0, hits=0;
    // Pivot masks p,q,r,s. Other pivot bits must be zero in each row.
    for (int p=1;p<1<<k;p*=2)
    for (int q=2*p;q<1<<k;q*=2)
    for (int r=2*q;r<1<<k;r*=2)
    for (int s=2*r;s<1<<k;s*=2)
    for (int a=p;a<2*p;a++)
    for (int b=q;b<2*q;b++) if (!(b&p))
    for (int c=r;c<2*r;c++) if (!(c&(p|q)))
    for (int d=s;d<2*s;d++) if (!(d&(p|q|r))) {
        count++;
        hits+=quotient(x[a]&x[b]&x[c]&x[d])==target;
    }
    cout<<count<<" "<<hits<<"\n";
}
