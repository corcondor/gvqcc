// Verify the 13-AND cut in the 900Q DQI research note. C++17, no KMB required.
// Compile with assertions enabled. Coordinates use (0,1), (0,2), ..., (6,7).
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>

namespace {
using Row = unsigned;
using Basis = std::array<Row,28>;
constexpr Row target[] = {125671210,214453756,81412484,211714436,
                          3764918,120288181,255699702,213909638};
constexpr Row witness[][2] = {
    {1,2},{4,8},{16,32},{64,128},{223,118},{178,83},{161,211},
    {220,116},{249,111},{20,44},{204,68},{214,175},{139,206}
};
Row product[1 << 20] = {};
Basis quotient{};

Row wedge(Row a, Row b) {
    Row result = 0, k = 0;
    for (int i=0; i<8; ++i)
        for (int j=i+1; j<8; ++j) {
            Row coefficient = ((a>>i)&(b>>j)) ^ ((a>>j)&(b>>i));
            result |= (coefficient&1) << k++;
        }
    return result;
}
bool insert(Basis& basis, Row v) {
    for (int j=27; j>=0; --j) {
        if (!(v>>j&1)) continue;
        if (!basis[j]) {
            basis[j]=v;
            return true;
        }
        v ^= basis[j];
    }
    return false;
}
Row project(Row v) {
    Row s=0;
    for (int i=27; i>=0; --i) {
        if (quotient[i]) v ^= (v>>i&1)*quotient[i];
        else s=(s<<1)|(v>>i&1);
    }
    return s;
}
}

int main() {
#ifdef NDEBUG
    std::cerr << "Enable assertions\n";
    return 2;
#endif
    Basis actual{};
    for (auto pair : witness) assert(insert(actual, wedge(pair[0],pair[1])));
    for (Row t : target) {
        assert(insert(quotient,t));
        assert(!insert(actual,t));
    }
    // Only the two least positive elements of each binary plane are used.
    std::vector<Row> keys;
    for (Row a=1; a<=255; ++a)
        for (Row b=a+1; b<=255; ++b) if (b<(a^b)) {
            Row p=wedge(a,b), s=project(p);
            assert(s && !product[s]);
            product[s]=p;
            keys.push_back(s);
        }
    assert(keys.size()==10795);
    std::sort(keys.begin(),keys.end());

    // For a fixed a each pair is stored once. Its representatives together
    // with product[a] must be independent for a solution of size 12.
    long long lines=0, trials=0;
    int best=0;
    for (Row a : keys) {
        std::vector<Row> pairs;
        for (Row d : keys) if (d<(a^d) && product[a^d] &&
                                 (product[a]^product[d]^product[a^d]))
            pairs.push_back(d);
        for (Row b : pairs) if (a<b) {
            ++lines;
            Row c=b^a;
            for (Row d : pairs) if (d!=b) {
                int occupied=5+bool(product[d^b])+bool(product[d^c]);
                if (occupied<6) continue;
                Row plane[] = {0,a,b,c,d,d^a,d^b,d^c};
                for (Row e : pairs) {
                    if (e==d || e==b || e==(d^b)) continue;
                    int count=occupied+2;
                    for (int j=2; j<8; ++j) count+=bool(product[e^plane[j]]);
                    if (count<12) continue;
                    ++trials;
                    Basis found{};
                    int dim=0;
                    for (int i=1; i<16; ++i)
                        dim+=insert(found,product[plane[i&7]^(i>=8?e:0)]);
                    best=std::max(best,dim);
                    if (dim>=12) {
                        std::cerr << "Found a shorter span\n";
                        return 1;
                    }
                }
            }
        }
    }
    assert(lines==95200 && trials==3678993);
    std::cout << "13 products verified. Full lines " << lines
              << ", extension trials with repetitions " << trials
              << ", maximum dimension " << best << '\n';
}
