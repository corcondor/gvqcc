// Exact enumeration on the cube of labeled switching classes, *not* modulo vertex permutations.
// Only n <= 8: each coordinate fits in 12 bits (<=2880), b3 fits in 6 bits.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Word = uint64_t;
using Mask = uint32_t;

struct Stats {
    int64_t one=0, two=0, pair=0, oneHits=0, twoHits=0, pairHits=0;
};

// Equality with the center in the punctured balls of radii 1, 2. Also any
// pair collision in the closed ball of radius 1. Every field is a count.
Stats stats(const vector<Word>& table, const vector<Mask>& flips) {
    Stats s;
    for (size_t x=0; x<table.size(); ++x) {
        const Word z=table[x];
        int a=0, b=0, c=0;
        for (size_t i=0; i<flips.size(); ++i) {
            const Mask u=flips[i];
            const Word y=table[x^u];
            a+=(y==z);
            for (size_t j=0; j<i; ++j) {
                const Mask v=flips[j];
                b+=(table[x^u^v]==z);
                c+=(y==table[x^v]);
            }
        }
        s.one+=(a>0); s.two+=(a+b>0); s.pair+=(a+c>0);
        s.oneHits+=a; s.twoHits+=a+b; s.pairHits+=a+c;
    }
    return s;
}

void print(const Stats& s) {
    cout << "{\"centers_with_hit_r1\":"<<s.one<<",\"centers_with_hit_r2\":"<<s.two
         <<",\"centers_with_pair_r1\":"<<s.pair<<",\"total_hits_r1\":"<<s.oneHits
         <<",\"total_hits_r2\":"<<s.twoHits<<",\"total_pairs_r1\":"<<s.pairHits<<"}";
}

void census(int n) {
    Mask edge[8][8]={};
    vector<Mask> flips;
    // Edges incident to 0 are initially positive. Flipping 0i, then switching
    // at i to renormalize the star, toggles every non-root edge incident to i.
    int bits=0;
    for (int i=1;i<n;i++) for (int j=i+1;j<n;j++) {
        edge[i][j]=edge[j][i]=1u<<bits++;
        flips.push_back(edge[i][j]);
    }
    for (int i=1;i<n;i++) {
        Mask m=0;
        for (int j=1;j<n;j++) m^=edge[i][j];
        flips.push_back(m);
    }
    int N=1<<bits;
    vector<Word> exact(N), reduced(N);
    for (int len=3;len<=n;len++) {
        vector<int> a(N);
        int count=0;
        array<int,8> path{};
        auto visit=[&](auto&& self, int l, int used, Mask m) -> void {
            if (l==len) {
                if (path[1]<path[l-1]) {
                    ++a[m^edge[path[0]][path[l-1]]];
                    ++count;
                }
                return;
            }
            for(int v=path[0]+1;v<n;v++) if(!(used&(1<<v))) {
                path[l]=v;
                self(self,l+1,used|(1<<v),m^edge[path[l-1]][v]);
            }
        };
        for(int v=0;v+len<=n;v++) {path[0]=v; visit(visit,1,1<<v,0);}
        int falling=1;
        for(int t=0;t<len;t++) falling*=n-t;
        if (count*2*len!=falling) throw runtime_error("cycle count");
        for(int w=1;w<N;w*=2) for(int start=0;start<N;start+=2*w) for(int k=start;k<start+w;k++) {
            int p=a[k],q=a[k+w]; a[k]=p+q; a[k+w]=p-q;
        }
        int width=len==3?6:len==4?8:12;
        int64_t norm=0;
        for(int i=0;i<N;i++) {
            int b=(count-a[i])/2;
            if (2*b!=count-a[i] || b<0 || b>=1<<width) throw runtime_error("field overflow");
            exact[i]=(exact[i]<<width)|Word(b);
            reduced[i]=3*reduced[i]+b%3;
            norm+=int64_t(a[i])*a[i];
        }
        if (norm!=int64_t(N)*count) throw runtime_error("Parseval");
    }
    cout << "  {\"n\":"<<n<<",\"labeled_switching_classes\":"<<N<<",\"exact\":";
    print(stats(exact,flips)); cout<<",\"mod3\":"; print(stats(reduced,flips));
    sort(exact.begin(),exact.end());
    cout << ",\"distinct_vectors\":"<<(unique(exact.begin(),exact.end())-exact.begin())<<"}";
}
int main(int argc,char**argv) {
    int limit=argc>1?stoi(argv[1]):8;
    if(limit<4||limit>8) return 2;
    cout<<"[\n";
    for(int n=4;n<=limit;n++) {if(n>4) cout<<",\n"; census(n);}
    cout<<"\n]\n";
}
