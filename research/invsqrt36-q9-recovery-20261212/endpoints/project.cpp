// Reduce target columns modulo the span of the preceding generators, over GF(2).
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>
using U=uint64_t;
int main() {
    int k,m,w;
    if (scanf("%d%d%d",&k,&m,&w)!=3 || (w!=128 && w!=512) || getchar()!='\n') return 2;
    const int n=w*64;
    std::vector<U> A(n*w),R(w),out(w);
    std::vector<bool> used(n);
    int rank=0;
    for (int i=0;i<k+m;i++) {
        std::memset(out.data(),0,8*w);
        if (fread(R.data(),8,w,stdin)!=(size_t)w) return 3;
        for (int j=w-1;j>=0;j--) while(R[j]) {
            int l=j*64+63-__builtin_clzll(R[j]);
            if(used[l]) {
                U*p=&A[l*w];
                for(int t=0;t<=j;t++) R[t]^=p[t];
            } else if(i<k) {
                used[l]=1;rank++;
                std::memcpy(&A[l*w],R.data(),(j+1)*8);goto done;
            } else {
                out[j]^=U(1)<<(l%64);
                R[j]^=U(1)<<(l%64);
            }
        }
        done: if(i>=k) fwrite(out.data(),8,w,stdout);
    }
    fprintf(stderr,"%d\n",rank);
}
