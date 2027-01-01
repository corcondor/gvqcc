// Replay a deleted prefix product with two arbitrary Boolean replacements.
// A lane is one address and one assignment to the two replacement products.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Word = uint64_t;
using Row = array<Word, 4>;
struct Op { int type, t, x, y, id; };
struct Test {
    int size;
    Word init[46], target[35];
};

static bool independent(const Row *a) {
    // For each address choose at most one discrepancy. Test whether the
    // nonempty sums from 3 addresses and 4 addresses can cancel.
    Word slots[512] = {}, sums[625] = {};
    auto locate = [&](Word value) {
        int p = (value * 0x9e3779b97f4a7c15ULL) >> 55;
        while (slots[p] && slots[p] != value) p = (p + 1) & 511;
        return p;
    };
    for (int group=0; group<2; ++group) {
        int n = 1;
        for (int i=0; i<3+group; ++i) {
            for (int t=0; t<4; ++t)
                for (int j=0; j<n; j++) {
                    Word w = sums[j] ^ (*a)[t];
                    if (!w) return false;
                    sums[(1+t)*n+j] = w;
                }
            n *= 5;
            ++a;
        }
        if (!group) {
            for (int j=1; j<n; ++j) slots[locate(sums[j])] = sums[j];
        } else {
            for (int j=1; j<n; ++j) if (slots[locate(sums[j])]) return false;
        }
    }
    return true;
}

static int witness(const Test &t, const vector<Op> &ops, int drop, int u, int v) {
    Word q[128] = {};
    copy(t.init, t.init+46, q);
    for (auto op : ops) {
        if (op.type == 1) {
            q[op.t] ^= q[op.x];
        } else if (op.type == 2) {
            Word prod = q[op.x] & q[op.y];
            if (op.id == u) prod = 0xaaaaaaaaaaaaaaaaULL;
            if (op.id == v) prod = 0xccccccccccccccccULL;
            if (op.id != drop) q[op.t] ^= prod;
        } else if (op.type == 0) {
            q[op.t] = ~q[op.t];
        } else {
            q[op.t] = 0;
        }
    }
    Word d[35] = {};
    for (int i=0; i<35; i++) d[i] = q[11+i] ^ t.target[i];
    Row rows[16] = {};
    for (int j=0; j<t.size; ++j) {
        for (int k=0; k<35; ++k) {
            Word e = d[k] >> (j*4);
            for (int i=0; i<4; ++i) rows[j][i] |= ((e >> i) & 1) << k;
        }
        if (j >= 6 && independent(rows+j-6)) return j-6;
    }
    return -1;
}

using Grid = array<Word,19>;

struct Space {
    // All fundamental cycles of K_(76,16) with the row-0/column-0 tree.
    Grid vectors[320];
    int pivot[1216];
    int dim = 0;
    Space() { fill(begin(pivot), end(pivot), -1); }
    void insert(Grid value) {
        constexpr Word stride = 0x0001000100010001ULL;
        Word first = (value[0] & 65535) * stride;
        for (auto &w : value) {
            w ^= first;
            w ^= (w & stride) * 65535;
        }
        for (int i=18; i>=0; i--) {
            while (value[i]) {
                int lead = 64*i + 63 - __builtin_clzll(value[i]);
                int old = pivot[lead];
                if (old < 0) {
                    assert(dim < 320);
                    pivot[lead] = dim;
                    vectors[dim++] = value;
                    return;
                }
                for (int j=0; j<=i; ++j) value[j] ^= vectors[old][j];
            }
        }
    }
};

static int need(const Grid *inputs, const vector<Op> &ops, int a, int b, int start=0, unsigned mask=0) {
    Grid q[128] = {};
    Space space;
    for (int i=0; i<46; ++i) space.insert(q[i] = inputs[i]);
    for (auto op : ops) {
        auto &out = q[op.t];
        if (op.type == 1) {
            for (int j=0; j<19; ++j) out[j] ^= q[op.x][j];
        } else if (op.type == 2) {
            int here = op.id;
            if (here == a || here == b) continue;
            if (here >= start && here-start < 20 && ((mask >> (here-start)) & 1)) continue;
            Grid value;
            for (int j=0; j<19; ++j) {
                value[j] = q[op.x][j] & q[op.y][j];
                out[j] ^= value[j];
            }
            space.insert(value);
        } else if (op.type == 0) {
            for (auto &w : out) w = ~w;
        } else {
            out.fill(0);
        }
    }
    int before = space.dim;
    for (int j=46; j<81; ++j) space.insert(inputs[j]);
    return space.dim - before;
}

int main(int argc, char **argv) {
    const bool cycles = argc>1;
    const bool blocks = cycles && string(argv[1])=="blocks";
    int nb;
    cin >> nb;
    cout << "[\n";
    for (int bank=0; bank<nb; ++bank) {
        int k,n,m,p;
        cin >> k >> n >> m >> p;
        vector<int> order(m);
        for (int &id : order) cin >> id;
        int position = 0;
        vector<Op> ops(p);
        for (auto &op : ops) {
            cin >> op.type >> op.t >> op.x >> op.y;
            if (op.type == 2) op.id = order.at(position++);
        }
        assert(position == m);
        Grid inputs[81];
        for (auto &g : inputs) for (auto &x : g) cin >> x;
        vector<Test> tests(n);
        for (auto &t : tests) {
            cin >> t.size;
            for (auto &v : t.init) cin >> v;
            for (auto &v : t.target) cin >> v;
        }
        assert(cin && 7<=tests.front().size && tests.front().size<=16);
        if (blocks) {
            // All subsets of size at least three in disjoint blocks of 12.
            // Also include intervals crossing a block boundary, length 3..20.
            int hist[21][36] = {};
            auto check = [&](int start, unsigned mask) {
                int removed = __builtin_popcount(mask);
                if (removed < 3) return;
                int r = need(inputs, ops, -1, -1, start, mask);
                ++hist[removed][r];
            };
            for (int i=0; i<n; i+=12)
                for (unsigned mask=1; mask<(1U<<min(12,n-i)); ++mask)
                    check(i, mask);
            for (int i=0; i<n; ++i)
                for (int length=3; length<=20 && i+length<=n; ++length)
                    if (i/12 != (i+length-1)/12) check(i, (1U<<length)-1);
            cout << "{\"bank\":" << k << ",\"block_histograms\":{";
            for (int j=3; j<=20; ++j) {
                cout << (j==3?"":",") << "\"" << j << "\":{";
                bool first=true;
                for (int r=0; r<36; ++r) if (hist[j][r]) {
                    cout << (first?"":",") << "\"" << r << "\":" << hist[j][r];
                    first=false;
                }
                cout << "}";
            }
            cout << "}}" << (bank+1<nb?",":"") << endl;
            continue;
        }
        if (cycles) {
            assert(need(inputs, ops, -1, -1) == 0);
            int histogram[3][36] = {};
            for (int i=0; i<n; i++) {
                ++histogram[0][need(inputs, ops, i, -1)];
                for (int j=i+1; j<m; j++)
                    ++histogram[j<n?1:2][need(inputs, ops, i, j)];
            }
            cout << "{\"bank\":" << k << ",\"cycle_rank_histograms\":[";
            for (int j=0; j<3; ++j) {
                cout << (j?",[":"[");
                for (int r=0; r<36; ++r) cout << (r?",":"") << histogram[j][r];
                cout << "]";
            }
            cout << "]}" << (bank+1<nb?",":"") << endl;
            continue;
        }
        int histogram[10] = {}, failures=0, cases=0;
        for (int drop=0; drop<n; ++drop) {
            for (int u=0; u<n; u++) if (u!=drop)
                for (int v=u+1; v<n; v++) if (v!=drop) {
                    int j = witness(tests[drop], ops, drop, u, v);
                    ++cases;
                    if (j<0) {
                        if (failures++<20) cerr << k << " failed " << drop << " " << u << " " << v << "\n";
                    } else {
                        ++histogram[j];
                    }
                }
        }
        cout << "{\"bank\":" << k << ",\"prefix\":" << n << ",\"total\":" << m
             << ",\"cases\":" << cases << ",\"unresolved\":" << failures << ",\"windows\":[";
        for (int i=0; i<10; ++i) cout << (i?",":"") << histogram[i];
        cout << "]}" << (bank+1<nb?",":"") << endl;
    }
    cout << "]\n";
}
