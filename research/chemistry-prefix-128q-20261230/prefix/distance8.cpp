// Certify block distance >= 9 by halving the support and sorting syndromes.
// Also output all nonempty binary dependencies on at most 8 directions.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;
using W = uint64_t;
int main() {
    W s, a, b;
    vector<W> direction;
    vector<array<W, 3>> cols;
    while (cin >> s >> a >> b) {
        direction.push_back(s);
        cols.push_back({a, b, a ^ b});
    }
    const int n = cols.size();
    if (n < 2 || n >= 127) throw runtime_error("unexpected length");
    // One pass computes sizing, the second groups all values by their top bits.
    constexpr int m=16384;
    array<size_t,m+1> start{};
    array<size_t,m> put{};
    vector<W> all_syndromes;
    auto blocks = [&](auto&& self, int first, int depth, W value, bool count_only) -> void {
        auto u=value>>50;
        if(count_only) ++start[u+1];
        else all_syndromes[put[u]++]=value;
        if (depth < 4)
            for (int i = first; i < n; i++)
                for (auto v : cols[i]) self(self, i+1, depth+1, value ^ v,count_only);
    };
    blocks(blocks,0,0,0,true);
    for(int j=0;j<m;j++){put[j]=start[j];start[j+1]+=start[j];}
    all_syndromes.resize(start[m]);
    blocks(blocks,0,0,0,false);
    for(int j=0;j<m;j++){
        if(put[j]!=start[j+1])throw runtime_error("count mismatch");
        auto a=all_syndromes.begin()+start[j],b=all_syndromes.begin()+start[j+1];
        sort(a,b);
        if(adjacent_find(a,b)!=b)throw runtime_error("control distance not certified");
    }
    cout << all_syndromes.size() << "\n";
    vector<pair<W,int>> h;
    h.reserve(4000000);
    auto generate = [&](auto&& self, int i, int depth, W val, int label) -> void {
        h.emplace_back(val, label);
        if (depth < 4)
            for (int r = i; r < n; r++)
                self(self, r+1, depth+1, val ^ direction[r], 128*label+r+1);
    };
    generate(generate, 0, 0, 0, 0);
    sort(h.begin(), h.end());
    set<set<int>> all;
    for (size_t i = 0; i < h.size(); i++)
        for (size_t j = i+1; j < h.size() && h[i].first == h[j].first; j++) {
            set<int> indices;
            for (auto x : {h[i].second, h[j].second})
                while (x) {
                    const int t = x%128-1;
                    if (!indices.insert(t).second) indices.erase(t);
                    x >>= 7;
                }
            all.insert(indices);
        }
    for (const auto& v : all) {
        for (int x : v) cout << x << " ";
        cout << "\n";
    }
}
