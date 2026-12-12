// Exact optimization of two quadratic forms under a shared g-row shift.
#include <array>
#include <cstdint>
#include <iostream>
using namespace std;
using Word = uint64_t;
constexpr int n = 36;
constexpr int mask_bit = 20;
constexpr Word mask_g = Word(1)<<mask_bit;
using Matrix = array<Word,n>;

struct Space {
    Matrix rows{};
    int rank = 0;
    Word reduce(Word x) const {
        while(x) {
            int j=__builtin_ctzll(x);
            if(!rows[j]) break;
            x^=rows[j];
        }
        return x;
    }
    void insert(Word x) {
        x=reduce(x);
        if(x) { rows[__builtin_ctzll(x)]=x; rank++; }
    }
    void project(const Matrix &m) {
        for(int i=0;i<n;i++) if(i!=mask_bit) insert(m[i]&~mask_g);
    }
};

Matrix operator^(const Matrix &a,const Matrix &b){
    Matrix result;
    for(int i=0;i<n;i++) result[i]=a[i]^b[i];
    return result;
}

template<int k>
array<Matrix,k+1> read() {
    array<Matrix,k+1> m{};
    for(auto &row:m) for(auto &a:row) cin>>a;
    return m;
}

int main(){
    auto m=read<16>();
    auto n0=read<8>();
    if(!cin) return 2;
    array<Matrix,256> second;
    second[0]=n0[0];
    for(int t=1;t<256;t++)
        second[t]=second[t&(t-1)]^n0[1+__builtin_ctz(t)];
    Matrix first=m[0];
    uint64_t histogram[19][19][2]={};
    int best=100, i_best=0, j_best=0;
    for(int r=0;r<65536;r++){
        if(r) first=first^m[1+__builtin_ctz(r)];
        int i=r^(r>>1);
        Space a;
        a.project(first);
        if(a.rank%2) return 3;
        for(int j=0;j<256;j++){
            Matrix t=first^second[j];
            Space b;
            b.project(t);
            if(b.rank%2) return 4;
            int cost_r=a.rank/2, cost_t=b.rank/2;
            // Check whether the g-row of S lies in im(A)+im(B).
            Word u=b.reduce(second[j][mask_bit]);
            if(u) {
                for(Word v:a.rows) if(v) b.insert(v);
                u=b.reduce(u);
            }
            int extra=bool(u);
            histogram[cost_r][cost_t][extra]++;
            if(cost_r+cost_t+extra<best){
                best=cost_r+cost_t+extra; i_best=i; j_best=j;
            }
        }
    }
    cout<<best<<" "<<i_best<<" "<<j_best<<"\n";
    for(int i=0;i<=18;i++)for(int j=0;j<=18;j++)for(int r=0;r<=1;r++)
        if(histogram[i][j][r]) cout<<i<<" "<<j<<" "<<r<<" "<<histogram[i][j][r]<<"\n";
}
