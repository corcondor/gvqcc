// SPDX-License-Identifier: Apache-2.0
// Classical mask interpolation on one norm class and its raw-syndrome phase.
#include "gates.hpp"
#include <filesystem>

namespace {
constexpr int order=65, classes=63, field_bits=12, parent_bits=317401;
constexpr int coeff=parent_bits, stage=coeff+order*field_bits, parity=stage+order*field_bits;
constexpr int r=5, s=13;

struct Columns {
    vector<uint8_t> code;
    array<vector<U>,8> arguments;

    void xor_bit(int dest,int src) {
        assert(dest!=src);
        code.push_back(0xC2);
        arguments[6].push_back(dest);
        arguments[7].push_back(src);
    }
    void clear(int dest) {
        code.push_back(0x40);
        arguments[6].push_back(dest);
    }
    void phase(int target,int condition) {
        code.push_back(0x90);
        arguments[5].push_back(target);
        arguments[7].push_back(condition);
    }
    void write(const filesystem::path& name) const {
        ofstream out(name,ios::binary);
        scalar(out,L(code.size()));
        for (const auto& col:arguments) scalar(out,L(col.size()*sizeof(U)));
        out.write(reinterpret_cast<const char*>(code.data()),code.size());
        for (const auto& col:arguments)
            if (!col.empty()) out.write(reinterpret_cast<const char*>(col.data()),col.size()*sizeof(U));
        if (!out) throw runtime_error("cannot write "+name.string());
    }
};

int trace(int x) {
    int total=0;
    for (int i=0; i<field_bits; ++i) {
        total^=x;
        x=mul(x,x);
    }
    assert(total==0 || total==1);
    return total;
}

int trace_bits(int x) {
    int result=0;
    for (int j=0; j<field_bits; ++j) result|=trace(mul(x,1<<j))<<j;
    return result;
}

struct FieldMaps {
    array<int,4096> mask{}, from_mask{};

    FieldMaps() {
        from_mask.fill(-1);
        for (int x=0; x<4096; ++x) {
            mask[x]=trace_bits(x);
            assert(from_mask[mask[x]]==-1);
            from_mask[mask[x]]=x;
        }
    }
};

template<class F>
void linear(Columns& tape,int input,int output,const F& image) {
    for (int j=0; j<field_bits; ++j) {
        int bits=image(j);
        while (bits) {
            tape.xor_bit(output+countr_zero(unsigned(bits)),input+j);
            bits&=bits-1;
        }
    }
}

int exponent(int k) { return k ? k : order; }
int slot(int base,int word) { return base+field_bits*word; }
int public_mask(int a,int b) { return slot(0,a+classes*b); }
void clear_stage(Columns& tape) {
    for (int bit=stage; bit<parity; ++bit) tape.clear(bit);
}

void interpolate(Columns& tape,int klass,const FieldMaps& maps) {
    const int omega_inv=pw(2,4095-classes), lift_inv=pw(2,(4095-klass)%4095);
    for (int j1=0; j1<r; ++j1) for (int k2=0; k2<s; ++k2)
        for (int j2=0; j2<s; ++j2) {
            const int base=public_mask(klass,j1+r*j2);
            const int f=pw(omega_inv,r*j2*k2);
            linear(tape,base,slot(stage,j1+r*k2),[&](int i) {
                return mul(f,maps.from_mask[1<<i]);
            });
        }
    for (int k=0; k<order; ++k) for (int j1=0; j1<r; ++j1) {
        const int f=mul(pw(omega_inv,j1*k),pw(lift_inv,exponent(k)));
        linear(tape,slot(stage,j1+r*(k%s)),slot(coeff,k),[&](int i) {return mul(f,1<<i);});
    }
    clear_stage(tape);
}

void apply_phase(Columns& tape,const array<int,840>& raw,const FieldMaps& maps) {
    for (int k=0; k<order; ++k) {
        for (int b=0; b<field_bits; ++b) {
            for (int i=0; i<field_bits; ++i)
                if ((maps.mask[1<<i]>>b)&1) tape.xor_bit(parity,slot(coeff,k)+i);
            tape.phase(raw[field_bits*(exponent(k)-1)+b],parity);
            tape.clear(parity);
        }
    }
}

void evaluate(Columns& tape,const FieldMaps& maps) {
    const int omega=pw(2,classes);
    for (int a=0; a<classes; ++a) {
        const int lift=pw(2,a);
        for (int j1=0; j1<r; ++j1) for (int k2=0; k2<s; ++k2)
            for (int j2=0; j2<s; ++j2) {
                const int j=j1+r*j2, f=mul(pw(omega,r*j2*k2),pw(lift,exponent(j)));
                linear(tape,slot(coeff,j),slot(stage,j1+r*k2),[&](int i) {return mul(f,1<<i);});
            }
        for (int k=0; k<order; ++k) for (int j1=0; j1<r; ++j1) {
            const int f=pw(omega,j1*k);
            linear(tape,slot(stage,j1+r*(k%s)),public_mask(a,k),[&](int i) {
                return maps.mask[mul(f,1<<i)];
            });
        }
        clear_stage(tape);
    }
}
}

int main(int argc,char** argv) try {
    if (argc!=4) throw runtime_error("usage: norm_dual_boundary DIRECTORY CLASS SYNDROME-WIRES");
    const filesystem::path output=argv[1];
    const int klass=stoi(argv[2]);
    if (klass<0 || klass>=classes) throw runtime_error("invalid norm class");
    ifstream wire_file(argv[3]);
    array<int,840> raw{};
    set<int> unique;
    for (auto& q:raw)
        if (!(wire_file>>q) || q<0 || q>=900 || !unique.insert(q).second)
            throw runtime_error("invalid ordered syndrome wires");
    filesystem::create_directories(output);
    const FieldMaps maps;
    Columns interpolation,phase,evaluation,cleanup;
    interpolate(interpolation,klass,maps);
    apply_phase(phase,raw,maps);
    evaluate(evaluation,maps);
    for (int i=coeff; i<stage; ++i) cleanup.clear(i);
    interpolation.write(output/"interpolate.cols");
    phase.write(output/"syndrome-phase.cols");
    evaluation.write(output/"evaluate.cols");
    cleanup.write(output/"clear-coefficients.cols");
    cout<<"mask transform: "<<evaluation.code.size()<<" instructions per evaluation\n";
} catch (const exception& error) {
    cerr<<error.what()<<'\n';
    return 1;
}
