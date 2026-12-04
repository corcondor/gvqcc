#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>
using Words = std::array<unsigned char,75>;
using Vector = std::array<double,76>;

extern "C" unsigned long long smallest(const int *edges, const unsigned char *base,
        const unsigned char *codes, int dim, int nkeep, int cap_exp, unsigned long long seed,
        unsigned long long *cert, double *dist) {
    std::array<double,128> cs,ss;
    for (int i=0;i<128;i++) { cs[i]=std::cos(std::acos(-1.)*i/64); ss[i]=std::sin(std::acos(-1.)*i/64); }
    auto orbital=[&](const Words& w, Vector& v) {
        v.fill(0.); v[0]=1.;
        for (int j=0;j<75;j++) {
            int l=edges[2*j],r=edges[2*j+1];
            double old=v[l];v[r]=old*ss[w[j]];v[l]=old*cs[w[j]];
        }
    };
    Words w;std::copy(base,base+75,w.begin());Vector old,v;orbital(w,old);
    std::vector<std::pair<double,unsigned long long>> best;
    unsigned long long prev=0,mask=0,limit=1ULL<<std::min(cap_exp,dim);
    for (unsigned long long t=1;t<limit;t++) {
        unsigned long long current;
        if(dim<=cap_exp)current=t^(t>>1);
        else {
            seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;
            current=seed&((1ULL<<dim)-1);
        }
        mask=current^prev;prev=current;
        while(mask) {
            int b=__builtin_ctzll(mask);mask&=mask-1;
            for(int j=0;j<75;j++) w[j]^=codes[75*b+j];
        }
        orbital(w,v);double x=0.;
        for(int j=0;j<76;j++)x+=v[j]*old[j];
        double d=1.-x*x;
        if(d<1e-14 || (int(best.size())==nkeep && d>=best.front().first))continue;
        if(int(best.size())==nkeep) {std::pop_heap(best.begin(),best.end());best.pop_back();}
        best.emplace_back(d,current);std::push_heap(best.begin(),best.end());
    }
    std::sort(best.begin(),best.end());
    for(int k=0;k<nkeep;k++){
        if(k<int(best.size())){dist[k]=best[k].first;cert[k]=best[k].second;}
        else {dist[k]=0.;cert[k]=0;}
    }
    return limit-1;
}
