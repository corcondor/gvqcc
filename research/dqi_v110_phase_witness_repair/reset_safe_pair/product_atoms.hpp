#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <unordered_map>

// Atoms denote exact Boolean functions; keys are unordered atom pairs,
// compared exactly by unordered_map (hash collisions are not evidence).
struct ProductAtoms {
    std::unordered_map<uint64_t,uint32_t> ids;
    template<class F,class Fresh>
    F multiply(F const& a,F const& b,Fresh fresh) {
        if(!a.n) return a.c?b:a;
        if(!b.n) return b.c?a:b;
        std::array<uint64_t,81> terms{};
        unsigned n=0;
        for(unsigned i=0;i<unsigned(a.n)+a.c;i++) {
            uint32_t x=i<a.n?a.a[i]:0;
            for(unsigned j=0;j<unsigned(b.n)+b.c;j++) {
                uint32_t y=j<b.n?b.a[j]:0;
                uint32_t lo=std::min(x,y),hi=std::max(x,y);
                // x*x=x, and atom 0 is the constant 1.
                if(lo==hi) lo=0;
                terms[n++]=(uint64_t(lo)<<32)|hi;
            }
        }
        std::sort(terms.begin(),terms.begin()+n);
        F out; std::array<uint64_t,F::cap> keys{}; unsigned nk=0;
        for(unsigned i=0,j;i<n;i=j) {
            for(j=i+1;j<n&&terms[j]==terms[i];j++) {}
            if(!((j-i)&1)) continue;
            if(!terms[i]) {out.c=1;continue;}
            if(nk==F::cap) return fresh(); // conservative loss of precision
            keys[nk++]=terms[i];
        }
        std::array<uint32_t,F::cap> symbols{};
        for(unsigned i=0;i<nk;i++) {
            uint64_t k=keys[i];
            if(!(k>>32)) symbols[i]=uint32_t(k);
            else {
                auto it=ids.find(k);
                if(it==ids.end()) it=ids.emplace(k,fresh().a[0]).first;
                symbols[i]=it->second;
            }
        }
        // A linear atom can itself be a previously interned product.
        // Cancel duplicates again after translating keys to atom IDs.
        std::sort(symbols.begin(),symbols.begin()+nk);
        for(unsigned i=0,j;i<nk;i=j) {
            for(j=i+1;j<nk&&symbols[j]==symbols[i];j++) {}
            if((j-i)&1) out.a[out.n++]=symbols[i];
        }
        return out;
    }
};
