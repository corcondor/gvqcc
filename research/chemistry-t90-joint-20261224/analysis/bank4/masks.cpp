// Bank 4, column 13. Enumerate all 23 high coordinates of a row.
// The lower 6 variables give the 64 lanes of a bit slice. The other 17
// variables are updated in Gray order. The m23 products are evaluated in
// the parent's order. A scalar evaluation verifies each surviving mask.
#include <cassert>
#include <cstdio>
#include <vector>
using U = unsigned long long;
using W = unsigned;
constexpr W INNER = 6, D = 23, M = 24, T = 121, L = 2*(M+T);
struct Row {
    W y, rhs, bias[L];
};
U control[L], linear[D], product[D][2];
W signals[T];
Row rows[76];

W eval(const Row& r, U x) {
    W z = r.rhs;
    for (W i=0; i<M+T; ++i) {
        bool a = __builtin_parityll(x & control[2*i]) ^ r.bias[2*i];
        bool b = __builtin_parityll(x & control[2*i+1]) ^ r.bias[2*i+1];
        if (!a || !b) continue;
        if (i<M) x |= 1ull << (i+D);
        else z ^= signals[i-M];
    }
    for (W j=0; j<D; ++j) z ^= __builtin_parityll(x & linear[j]) << j;
    return z;
}

U init(U u, W b) {
    U z = 0;
    for (W i=0; i<64; ++i) z |= U(__builtin_parityll(i & u)^b) << i;
    return z;
}

std::vector<W> solve(const Row& r) {
    U gate[L], lt[D], q[M], a[T], tab[4][64];
    std::vector<W> out;
    std::vector<W> flips[D], output_flips[D];
    for (W j=0; j<L; ++j) gate[j] = init(control[j], r.bias[j]);
    for (W j=0; j<D; ++j) lt[j] = init(linear[j], (r.rhs>>j)&1);
    for (W i=INNER; i<D; ++i) {
        for (W j=0; j<L; ++j) if ((control[j]>>i)&1) flips[i].push_back(j);
        for (W j=0; j<D; ++j) if ((linear[j]>>i)&1) output_flips[i].push_back(j);
    }
    for (W ix=0; ix<(1u<<(D-INNER)); ++ix) {
        W w = (ix^(ix>>1)) << INNER;
        if (ix) {
            W b = INNER + __builtin_ctz(ix);
            for (W j:flips[b]) gate[j] = ~gate[j];
            for (W j:output_flips[b]) lt[j] = ~lt[j];
        }
        for (W j=0; j<M; ++j) {
            U u=gate[2*j], v=gate[2*j+1];
            for (W k=control[2*j]>>D; k; k&=k-1) u ^= q[__builtin_ctz(k)];
            for (W k=control[2*j+1]>>D; k; k&=k-1) v ^= q[__builtin_ctz(k)];
            q[j] = u & v;
        }
        // Tabulate groups of six m23 values for the remaining controls.
        for (W i=0; i<4; ++i) {
            tab[i][0] = 0;
            for (W j=1; j<64; ++j)
                tab[i][j] = tab[i][j&(j-1)] ^ q[6*i+__builtin_ctz(j)];
        }
        auto get=[&](U z,W j) {
            return z ^ tab[0][j&63] ^ tab[1][(j>>6)&63]
                     ^ tab[2][(j>>12)&63] ^ tab[3][(j>>18)&63];
        };
        for (W i=0; i<T; ++i) {
            W j = 2*(M+i);
            a[i] = get(gate[j],control[j]>>D) & get(gate[j+1],control[j+1]>>D);
        }
        U alive = ~0ull;
        for (W j=0; j<16 && alive; ++j) {
            U h = get(lt[j],linear[j]>>D);
            for (W i=0; i<2; ++i)
                for (U k=product[j][i]; k; k&=k-1) h ^= a[64*i+__builtin_ctzll(k)];
            alive &= ~h;
        }
        for (U h=alive; h; h&=h-1) {
            W x = w | __builtin_ctzll(h);
            if (!eval(r,x)) out.push_back(x);
        }
    }
    return out;
}

int main() {
    W d,m,t,n;
    assert(scanf("%u%u%u%u",&d,&m,&t,&n)==4 && d==D && m==M && t==T && n==76);
    for (W i=0; i<L; ++i) {
        assert(scanf("%llu",control+i)==1);
        assert(!(control[i] >> (D + (i<2*M ? i/2 : M))));
    }
    for (auto& h:linear) assert(scanf("%llu",&h)==1);
    for (W j=0; j<D; ++j) for (W i=0; i<2; ++i) {
        U& h = product[j][i];
        assert(scanf("%llu",&h)==1);
        if (i) assert(!(h>>(T-64)));
        for (U k=h; k; k&=k-1) signals[64*i+__builtin_ctzll(k)] |= 1u<<j;
    }
    for (auto& r:rows) {
        assert(scanf("%u%u",&r.y,&r.rhs)==2);
        for (W& b:r.bias) assert(scanf("%u",&b)==1 && b<=1);
    }
    #pragma omp parallel for schedule(dynamic)
    for (int i=0; i<76; ++i) {
        auto a = solve(rows[i]);
        #pragma omp critical
        {
            printf("%u",rows[i].y);
            for (W v:a) printf(" %u",v);
            puts("");
        }
    }
}
