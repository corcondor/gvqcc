// Exhaust symmetric rank at most 17 for the shared GF(8) linear product.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using U = uint32_t;
using Mask = uint64_t;

struct Basis {
    std::array<U,21> rows{};
    std::array<U,21> expansions{};
    unsigned size=0;

    U reduce(U a, U& expr) const {
        for (int i=20; i>=0; --i) {
            if ((a>>i&1) && rows[i]) { a^=rows[i]; expr^=expansions[i]; }
        }
        return a;
    }

    bool add(U value) {
        U expr=0, a=reduce(value,expr);
        if (!a) return false;
        const unsigned pivot=31-std::countl_zero(a);
        rows[pivot]=a;
        expansions[pivot]=expr^(1u<<size++);
        return true;
    }
};

U outer(U a) {
    U result=0, k=0;
    for (unsigned i=0; i<6; ++i) {
        for (unsigned j=i; j<6; ++j, ++k) if ((a>>i&1)&&(a>>j&1)) result|=1u<<k;
    }
    return result;
}

struct Search {
    std::array<U,9> targets{};
    std::vector<Mask> accept;
    std::vector<std::pair<U,U>> answer;
    unsigned dimension=0;
    uint64_t checked=0;

    bool evaluate(Mask available) {
        ++checked;
        Basis basis;
        std::vector<U> vectors;
        while (available) {
            const U i=std::countr_zero(available)+1;
            available&=available-1;
            if (basis.add(outer(i))) vectors.push_back(i);
        }
        if (basis.size>17) throw std::runtime_error("wrong quotient dimension");
        std::array<U,9> transfer{};
        for (unsigned i=0;i<9;++i) if (basis.reduce(targets[i],transfer[i])) return false;
        for (unsigned i=0;i<vectors.size();++i) {
            U w=0;
            for (unsigned j=0;j<9;++j) w|=((transfer[j]>>i)&1)<<j;
            if (w) answer.emplace_back(vectors[i],w);
        }
        return true;
    }

    bool recurse(const std::array<U,4>& pivot, U nonpivot, unsigned row, Mask available) {
        // A dimension-6 multiplication map with no zero products has a
        // binary [r,6,6] coefficient code. The Griesmer bound gives r >= 14.
        if (std::popcount(available)<14) return false;
        if (row==4) return evaluate(available);
        const U rest=nonpivot&~((1u<<(pivot[row]+1))-1);
        for (U subset=rest;; subset=(subset-1)&rest) {
            const U v=subset|(1u<<pivot[row]);
            if (recurse(pivot,nonpivot,row+1,available&accept[v])) return true;
            if (!subset) break;
        }
        return false;
    }

    bool run() {
        Basis t;
        for (U v:targets) t.add(v);
        if (t.size!=9) throw std::runtime_error("expected a rank-9 output");
        std::array<U,64> quotient{};
        for (U a=1;a<64;++a) {
            U unused=0, rem=t.reduce(outer(a),unused), n=0;
            for (unsigned j=0;j<21;++j) if (!t.rows[j]) quotient[a]|=((rem>>j)&1)<<n++;
        }
        constexpr U N=1u<<(21-9);
        std::vector<U> dual{0};
        for (U v=1;v<N;++v) {
            // GL(2,GF(8)) substitutions in the two polynomial coefficients
            // move any ordered independent pair to these two chosen forms.
            if ((std::popcount(v&quotient[1])|std::popcount(v&quotient[8]))&1) continue;
            if (std::find(dual.begin(),dual.end(),v)!=dual.end()) continue;
            const auto old_size=dual.size();
            for (size_t i=0;i<old_size;++i) dual.push_back(dual[i]^v);
        }
        dimension=std::countr_zero(static_cast<U>(dual.size()));
        if (dimension!=10) throw std::runtime_error("chosen independent pair did not fix two constraints");
        accept.resize(dual.size());
        for (U i=0;i<dual.size();++i) for (U a=1;a<64;++a) {
            if (!(std::popcount(dual[i]&quotient[a])&1)) accept[i]|=1ull<<(a-1);
        }
        for (U a=0;a<dimension;++a) for (U b=a+1;b<dimension;++b)
            for (U c=b+1;c<dimension;++c) for (U d=c+1;d<dimension;++d) {
                const U others=((1u<<dimension)-1)^((1u<<a)|(1u<<b)|(1u<<c)|(1u<<d));
                if (recurse({a,b,c,d},others,0,(1ull<<63)-1)) return true;
            }
        return false;
    }
};

int main(int argc,char** argv) {
    if (argc!=3) throw std::runtime_error("usage: symmetric_search IN OUT");
    Search search;
    std::ifstream in(argv[1]);
    U a,b,c,count=0;
    while (in>>a>>b>>c) {
        if (a!=b || a<1 || a>=64 || c>=512) throw std::runtime_error("want a symmetric 6x6x9 tensor");
        for (unsigned j=0;j<9;++j) if (c>>j&1) search.targets[j]^=outer(a);
        ++count;
    }
    if (count!=18) throw std::runtime_error("want the full 18-product tensor");
    if (!search.run()) {
        std::cout<<"No symmetric rank at most 17, checked "<<search.checked<<" surviving subspaces\n";
        return 0;
    }
    std::ofstream out(argv[2]);
    std::array<U,9> checked{};
    for (auto [a,c]:search.answer) {
        for (unsigned j=0;j<9;++j) if (c>>j&1) checked[j]^=outer(a);
        out<<a<<' '<<a<<' '<<c<<'\n';
    }
    if (checked!=search.targets) throw std::runtime_error("new symmetric decomposition failed");
    std::cout<<search.answer.size()<<" terms, checked "<<search.checked<<" surviving subspaces\n";
}
