#include <stdint.h>
extern "C" void exact(int64_t *out, const uint8_t *P, const int64_t *v,int n,int d) {
    const int stride=(n+7)/8;
    for(int j=0;j<d;++j) {
        if(!v[j])continue;
        const uint8_t* x=P+j*stride;
        for(int i=0;i<stride;i++){
            unsigned b=x[i];
            while(b){int z=__builtin_ctz(b); int k=(i<<3)+z; if(k<n)out[k]+=v[j];b&=b-1;}
        }
    }
}
