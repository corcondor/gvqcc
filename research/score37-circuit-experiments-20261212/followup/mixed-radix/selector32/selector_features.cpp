// Screening of reachable affine substitutes on the exact input/coin panel.
// Certification is a separate replay of the entire resulting native circuit.
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using Word = unsigned long long;

struct Packed {
    std::array<Word,4> words{};
    Word& operator[](int index) { return words[index]; }
    Word operator[](int index) const { return words[index]; }
    Packed& operator^=(Packed other) { for (int i=0; i<4; ++i) words[i]^=other[i]; return *this; }
    Packed& operator|=(Packed other) { for (int i=0; i<4; ++i) words[i]|=other[i]; return *this; }
    Packed& operator&=(Packed other) { for (int i=0; i<4; ++i) words[i]&=other[i]; return *this; }
};
Packed operator^(Packed a, Packed b) { return a^=b; }
Packed operator|(Packed a, Packed b) { return a|=b; }
Packed operator&(Packed a, Packed b) { return a&=b; }
Packed operator~(Packed a) { for (int i=0; i<4; ++i) a[i]=~a[i]; return a; }

constexpr int lanes = 256, nqubits = 36, maxbits = 2200;
constexpr unsigned maxx = 3133452;
const Packed ones{{~0ULL,~0ULL,~0ULL,~0ULL}};
enum Kind {X,Z,CX,CZ,CCX,CCZ,SWAP,CSWAP,NEG,ZPOW,HMR,OST0,OST1,OINV,PUSH,POP,R};

struct Gate {int kind,a,b,c,cond,bit; Word ang;};

std::vector<Gate> load(const char* path) {
    FILE* f = std::fopen(path,"r");
    if (!f) std::abort();
    int n;
    if (std::fscanf(f,"%d",&n)!=1) std::abort();
    std::vector<Gate> gates(n);
    for (Gate& g : gates)
        if (std::fscanf(f,"%d %d %d %d %d %d %llu",&g.kind,&g.a,&g.b,&g.c,&g.cond,&g.bit,&g.ang)!=7)
            std::abort();
    std::fclose(f);
    return gates;
}

Word random(Word& s) {
    s += 0x9E3779B97F4A7C15ULL;
    Word z = s;
    z = (z^(z>>30))*0xBF58476D1CE4E5B9ULL;
    z = (z^(z>>27))*0x94D049BB133111EBULL;
    return z^(z>>31);
}

struct Panel {
    std::array<Packed,nqubits> q{};
    std::array<Packed,maxbits> bits{};
    Packed mask = ones;
    std::vector<Packed> scopes;
    Word seed;
    explicit Panel(unsigned batch, bool sequential=false, Word seed_start=37142887ULL) : seed(seed_start+batch) {
        for (int i=0;i<lanes;++i) {
            const unsigned input = sequential || batch<8 ? (batch*lanes+i+1) : 1+random(seed)%maxx;
            for(int j=0;j<22;++j)
                if ((input>>j)&1) q[j][i/64] |= 1ULL<<(i%64);
        }
    }
    Packed active(const Gate& o) const {
        return o.cond<0 ? mask : (mask & bits.at(o.cond));
    }
    void step(const Gate& o, Packed c) {
        Packed delta;
        switch(o.kind) {
            case X: q[o.a] ^= c; break;
            case CX: q[o.b] ^= q[o.a]&c; break;
            case CCX: q[o.c] ^= q[o.a]&q[o.b]&c; break;
            case SWAP: delta=(q[o.a]^q[o.b])&c; q[o.a]^=delta; q[o.b]^=delta; break;
            case CSWAP: delta=(q[o.b]^q[o.c])&q[o.a]&c; q[o.b]^=delta; q[o.c]^=delta; break;
            case HMR:
                delta = Packed{{random(seed),random(seed),random(seed),random(seed)}};
                bits.at(o.bit) = (bits.at(o.bit)&~c)|(delta&c);
                q[o.a]&=~c;
                break;
            case R: q[o.a]&=~c; break;
            case OST0: bits.at(o.bit)&=~c; break;
            case OST1: bits.at(o.bit)|=c; break;
            case OINV: bits.at(o.bit)^=c; break;
            case PUSH: scopes.push_back(mask); mask=c; break;
            case POP: mask=scopes.back(); scopes.pop_back(); break;
        }
    }
};

int emit_states(const std::vector<Gate>& gates,const char* output,const std::vector<int>& cuts) {
    FILE* f=std::fopen(output,"wb");
    if (!f) return 3;
    std::vector<Word> result(lanes*cuts.size());
    for (unsigned batch=0;batch*lanes<maxx;++batch) {
        Panel panel(batch,true,78342119);
        for (int i=0;i<=cuts.back();++i) {
            for (unsigned col=0;col<cuts.size();++col) {
                if (i!=cuts[col]) continue;
                for (int j=0;j<lanes;++j) result[j*cuts.size()+col]=0;
                for (int wire=0;wire<nqubits;++wire) {
                    for (int chunk=0;chunk<4;++chunk) {
                        Word ones=panel.q[wire][chunk];
                        while (ones) {
                            const auto lane=64*chunk+__builtin_ctzll(ones);
                            result[lane*cuts.size()+col]|=1ULL<<wire;
                            ones&=ones-1;
                        }
                    }
                }
            }
            if (i<cuts.back()) panel.step(gates[i],panel.active(gates[i]));
        }
        const unsigned remaining=maxx-batch*lanes;
        const unsigned live=remaining<lanes ? remaining : lanes;
        if (std::fwrite(result.data(),sizeof(Word),live*cuts.size(),f)!=live*cuts.size()) return 4;
    }
    std::fclose(f);
    return 0;
}

int emit_rotations(const std::vector<Gate>& gates,const char* output,const std::vector<int>& cuts) {
    FILE* f=std::fopen(output,"wb");
    if (!f) return 3;
    for (unsigned batch=0;batch*lanes<maxx;++batch) {
        Panel panel(batch,true,78342119);
        std::array<Word,lanes> result{};
        unsigned col=0;
        for (int i=0;i<=cuts.back();++i) {
            const auto& gate=gates[i];
            const Packed active=panel.active(gate);
            if (i==cuts[col]) {
                if (gate.kind!=ZPOW) return 2;
                const Packed triggered=panel.q[gate.a]&active;
                for (int chunk=0;chunk<4;++chunk) {
                    Word ones=triggered[chunk];
                    while (ones) {
                        const auto lane=64*chunk+__builtin_ctzll(ones);
                        result[lane]|=1ULL<<col;
                        ones&=ones-1;
                    }
                }
                ++col;
            }
            panel.step(gate,active);
        }
        const unsigned remaining=maxx-batch*lanes;
        const unsigned live=remaining<lanes ? remaining : lanes;
        if (std::fwrite(result.data(),sizeof(Word),live,f)!=live) return 4;
    }
    std::fclose(f);
    return 0;
}

int main(int argc,char** argv) {
    if (argc>=4) {
        const auto gates=load(argv[1]);
        const bool rotations=argv[2][0]=='-' && argv[2][1]=='r';
        std::vector<int> cuts;
        for(int i=rotations ? 4 : 3;i<argc;++i) {
            const int cut=std::atoi(argv[i]);
            if (cut<0 || cut>=static_cast<int>(gates.size()) || (!cuts.empty() && cut<=cuts.back())) return 2;
            cuts.push_back(cut);
        }
        if (cuts.empty() || (rotations && cuts.size()>64)) return 2;
        return rotations ? emit_rotations(gates,argv[3],cuts) : emit_states(gates,argv[2],cuts);
    }
    return 2;
}
