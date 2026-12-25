// Given 22 generators, test every product against a 31-dimensional target.
// Low 46 bits are the target syndrome, next nine bits the target modulo input.
#include <cstdint>
#include <cstdio>
#include <cassert>
using U = uint64_t;
constexpr int d = 22;
constexpr U mask = (U(1) << 46) - 1;
U table[d][d], row[d];
int main() {
    for (int i=1;i<d;i++) for (int j=i+1;j<d;j++) {
        unsigned long long x;
        assert(scanf("%llu",&x)==1);
        table[i][j]=table[j][i]=x;
    }
    // The constant and all diagonal products are already in the input span.
    for (unsigned n=1;n<(1U<<(d-1));n++) {
        int g = 1 + __builtin_ctz(n);
        U pivot[46], used=0;
        for (int i=1;i<d;i++) {
            row[i]^=table[g][i];
            U v=row[i];
            while (v&mask) {
                int j=__builtin_ctzll(v);
                if (!(used>>j & 1)) {
                    used |= U(1)<<j;
                    pivot[j]=v;
                    break;
                }
                v^=pivot[j];
            }
            if (!(v&mask) && v) return 1;
        }
    }
    printf("%u\n",(1U<<(d-1))-1);
}
