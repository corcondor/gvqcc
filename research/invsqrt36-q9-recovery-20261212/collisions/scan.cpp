// Exact pairs with equal values outside the designated idle coordinates.
#include <algorithm>
#include <cstdint>
#include <vector>
using namespace std;
using U = uint64_t;
extern "C" int scan(const U *word, int n, const U *position, int k,
                    U *count, unsigned *first, unsigned *second) {
    if (k<1 || k>18 || n<1 || n>(1<<22)) return 1;
    U remove = 0;
    for (int j=0;j<k;j++) remove |= U(1)<<position[j];
    vector<U> rows(n);
    vector<unsigned> codes(n);
    for (int i=0;i<n;i++) {
        rows[i] = ((word[i]&~remove)<<22) | i;
        for (int j=0;j<k;j++) codes[i]|=unsigned((word[i]>>position[j])&1)<<j;
    }
    sort(rows.begin(),rows.end());
    for (int i=0;i<n;) {
        int end=i+1;
        while (end<n && rows[end]>>22==rows[i]>>22) end++;
        for (int j=i;j<end;j++) {
            unsigned a=rows[j]&((1<<22)-1);
            for (int z=j+1;z<end;z++) {
                unsigned b=rows[z]&((1<<22)-1);
                unsigned d=codes[a]^codes[b];
                if (!count[d]++) {
                    first[d]=a+1;
                    second[d]=b+1;
                }
            }
        }
        i=end;
    }
    return 0;
}
