// SPDX-License-Identifier: Apache-2.0
// Research generator: packed Padé, mask FFT, and cyclic transposed phase.
#include <map>
#include "inverse12.hpp"

namespace {
constexpr int n = 70;
constexpr int w = 35;
constexpr int field = 4096;
constexpr int period = field-1;
constexpr int raw_bits = 12*period;
constexpr int mask_layers = 7;                // input, dual, and 5 FFT layers
constexpr int outcome = raw_bits*mask_layers;
constexpr int parity_bit = outcome+12;
constexpr int classical_width = parity_bit+1;
constexpr int width = 889;
constexpr int reachable = 888;
constexpr int flag = 881;
constexpr int chart = 882;
const Vec unit = basis_image(1);
const Vec aux_a = range(840,12), aux_b = range(852,12), aux_c = range(864,12);
const Vec aux_w = range(876,12);

Vec word(int i) { return range(12*i,12); }
void add(const Vec& from,const Vec& to,const Vec& map) {
    for (int i=0;i<int(from.size());++i)
        for (int j=0;j<int(to.size());++j)
            if (map[i]>>j&1) cx(from[i],to[j]);
}
void add_scaled(const Vec& from,const Vec& to,int c) {
    if (!c) return;
    for (int i=0;i<12;++i)
        for (int j : select_bits(mul(c,1<<i),to)) cx(from[i],j);
}
void muladd(const Vec& a,const Vec& b,const Vec& out) {
    bilinear(a,unit,b,unit,out);
}
void swap_q(int a,int b) {
    if (a!=b) tape.push_back({0x22,U(a),U(b)});
}
void swap_when(const Vec& a,const Vec& b,int c) {
    for (int i=0;i<12;++i) cswap(c,a[i],b[i]);
}
void mask_word(const Vec& src,const Vec& dst,int ctrl) {
    for (int i=0;i<12;++i) cc(ctrl,src[i],dst[i]);
}

void toggle_when(Vec positives,Vec negatives,int out) {
    array<bool,width> used{};
    used[out]=true;
    for (int q:negatives) { assert(!used[q]); used[q]=true; x(q); }
    for (int q:positives) { assert(!used[q]); used[q]=true; }
    positives.insert(positives.end(),negatives.begin(),negatives.end());
    Vec borrowed;
    for (int q=0;int(borrowed.size())+2<int(positives.size());++q) {
        assert(q<840);
        if (!used[q]) borrowed.push_back(q);
    }
    mcx(positives,out,borrowed,false);
    for (int q:negatives) x(q);
}
void toggle_nonzero(int activation,int src,int out) {
    cx(activation,out);
    toggle_when({activation},word(src),out);
}

// Each leaf gets a coherent flag for "this is the first nonzero word".
template<class Leaf>
void first_nonzero(const Vec& slots,int lo,int hi,int enable,int depth,const Leaf& leaf) {
    if (lo>=hi) return;
    if (hi-lo==1) { leaf(lo,enable); return; }
    int middle=(lo+hi)/2, next=875+depth;
    assert(next<flag);
    first_nonzero(slots,lo,middle,enable,depth+1,leaf);
    Vec zeros;
    for (int i=lo;i<middle;++i) {
        const Vec q=word(slots[i]);
        zeros.insert(zeros.end(),q.begin(),q.end());
    }
    const size_t first=tape.size();
    toggle_when({enable},zeros,next);
    const size_t ready=tape.size();
    first_nonzero(slots,middle,hi,next,depth+1,leaf);
    undo(first,ready);
}

void put_reachability(int last) {
    x(840);
    for (int s=0;s<last;++s) {
        Vec slots=range(2*s,last-s);
        first_nonzero(slots,0,int(slots.size()),840+s,0,[&](int offset,int on){
            toggle_nonzero(on,slots[offset],840+s+offset+1);
        });
    }
}
void extraction_flag(int p) {
    const int last=p/2;
    auto compute=tape.size();
    put_reachability(last);
    const auto ready=tape.size();
    for (int s=max(0,p+1-w);s<=last;++s) {
        // If the current pivot is at p and the block starts at 2*s,
        // its end is 2*(p+1-s) and must fit the 70-word tape.
        Vec zeros=range(24*s,12*(p-2*s));
        toggle_when({840+s},zeros,reachable);
        const Vec tail=word(p);
        zeros.insert(zeros.end(),tail.begin(),tail.end());
        toggle_when({840+s},zeros,reachable);
    }
    undo(compute,ready);
}
void expansion_flag(int s) {
    const auto start=tape.size();
    put_reachability(s/2);
    const auto ready=tape.size();
    cx(840+s/2,reachable);
    undo(start,ready);
}

// If the flag is off, both factors are zero and the controlled swaps are idle.
// Scalar inversion writes into aux_b and borrows aux_c (before the word swaps).
void guarded_scale(const Vec& values,int source,int enabled,bool reciprocal) {
    if (values.empty()) return;
    auto setup=tape.size();
    mask_word(word(source),aux_a,enabled);
    inverse12(aux_a,aux_b,range(864,9));
    auto ready=tape.size();
    const auto& forward=reciprocal?aux_b:aux_a;
    const auto& reverse=reciprocal?aux_a:aux_b;
    for (int j:values) {
        auto v=word(j);
        muladd(v,forward,aux_c);
        swap_when(v,aux_c,enabled);
        muladd(v,reverse,aux_c);
    }
    undo(setup,ready);
}

// H^255 = 1/H modulo z^70. Each factor is a descending triangular shear.
void invert_unit_suffix(int p) {
    for (int step:{2,4,16}) {
        const Vec frob=basis_image(step);
        for (int i=n-p-1;i>=step;--i) {
            Vec dest=word(p+i);
            for (int j=1;j<=i/step;++j) {
                Vec src=word(p+j);
                if (i==step*j) {
                    add(src,aux_a,frob);
                    mask_word(aux_a,dest,reachable);
                    add(src,aux_a,frob);
                    continue;
                }
                add(src,aux_a,frob);
                mask_word(aux_a,aux_b,reachable);
                muladd(aux_b,word(p+i-step*j),dest);
                mask_word(aux_a,aux_b,reachable);
                add(src,aux_a,frob);
            }
        }
    }
}
void extract_pivot(int p) {
    extraction_flag(p);
    guarded_scale(range(p+1,n-p-1),p,reachable,true);
    invert_unit_suffix(p);
    extraction_flag(p);
}
void chart_number(int s,bool output) {
    Vec slots;
    for (int i=0;i<(n-s)/2;++i) slots.push_back(s+(output?2*i:i));
    first_nonzero(slots,0,int(slots.size()),reachable,0,[&](int offset,int on){
        const auto start=tape.size();
        toggle_nonzero(on,slots[offset],flag);
        const auto ready=tape.size();
        for (int j=0;j<6;++j) if ((offset+1)>>j&1) cx(flag,chart+j);
        undo(start,ready);
    });
}
void chart_flag(int k) {
    Vec yes={reachable},no;
    for (int b=0;b<6;++b) (((k>>b)&1)?yes:no).push_back(chart+b);
    toggle_when(yes,no,flag);
}

void arrange_header(int s,int k) {
    Vec source(2*k);
    for (int i=0;i<k;++i) {
        source[2*i]=i;
        source[2*i+1]=k+i;
    }
    Vec now=range(0,2*k);
    for (int i=0;i<2*k;++i) {
        int j=int(find(now.begin()+i,now.end(),source[i])-now.begin());
        if (j!=i) {
            swap_when(word(s+i),word(s+j),flag);
            std::swap(now[i],now[j]);
        }
    }
}
void expand_one(int s,int k) {
    const int capacity=(n-s)/2;
    const int remainder=capacity-k;
    if (k==0) {
        // Empty fraction is 0/(1+z)^capacity with the same total capacity.
        for (int j=1;j<=capacity;++j)
            if ((j&capacity)==j) cx(flag,12*(s+2*j-1));
        return;
    }
    arrange_header(s,k);
    auto q_word=[&](int i){return s+2*i-1;};
    auto old_d=[&](int j){return s+2*k+2*j-1;};
    auto d_target=[&](int i){return i<=k?q_word(i):s+2*(i-1);};
    for (int i=k;i>=1;--i) {
        if (remainder) {
            const auto coefficient=word(q_word(i));
            mask_word(coefficient,aux_a,flag);
            for (int j=1;j<=remainder;++j)
                muladd(aux_a,word(old_d(j)),word(d_target(i+j)));
            mask_word(coefficient,aux_a,flag);
        }
    }
    Vec to_scale;
    for (int j=1;j<=remainder;++j) {
        mask_word(word(old_d(j)),word(d_target(j)),flag);
        to_scale.push_back(old_d(j));
    }
    guarded_scale(to_scale,s+2*(k-1),flag,false);
    for (int j=0;j<remainder;++j)
        swap_when(word(s+2*(k+j)),word(old_d(j+1)),flag);
}
void expand_start(int s) {
    expansion_flag(s);
    chart_number(s,false);
    for (int k=0;k<=(n-s)/2;++k) {
        chart_flag(k);
        expand_one(s,k);
        chart_flag(k);
    }
    chart_number(s,true);
    expansion_flag(s);
}

void bit_xor(int dst,int src) {
    assert(dst!=src);
    tape.push_back({0xC2,U(dst),0,0,U(src)});
}
void bit_reset(int dst) { tape.push_back({0x40,U(dst)}); }
void phase_if(int q,int c) { tape.push_back({0x90,U(q),0,0,U(c)}); }
void trace_reset_product(const Vec& left,const Vec& right,const Vec& value) {
    for (int i=0;i<12;++i) tape.push_back({0x50,U(value[i]),U(outcome+i)});
    for (const auto& p: product_terms) {
        const auto a=select_bits(p[0],left), b=select_bits(p[1],right);
        const auto begin=tape.size();
        for (size_t i=1;i<a.size();++i) cx(a[i],a[0]);
        for (size_t i=1;i<b.size();++i) cx(b[i],b[0]);
        const auto ready=tape.size();
        for (int bit:select_bits(p[2],range(outcome,12))) bit_xor(parity_bit,bit);
        tape.push_back({0xA0,U(a[0]),U(b[0]),0,U(parity_bit)});
        bit_reset(parity_bit);
        undo(begin,ready);
    }
    for (int i=0;i<12;++i) bit_reset(outcome+i);
}

int field_trace(int v) {
    int s=0;
    for (int i=0;i<12;++i) {s^=v;v=mul(v,v);}
    assert(s==0||s==1);
    return s;
}
int dual_bits(int v) {
    int s=0;
    for (int i=0;i<12;++i) s|=field_trace(mul(v,1<<i))<<i;
    return s;
}
void classical_scale(int dst,int src,int factor,bool raw=false,bool dual=false) {
    static const Vec undual=[](){
        Vec result(field);
        for (int i=0;i<field;++i) result[dual_bits(i)]=i;
        return result;
    }();
    if (!factor) return;
    for (int i=0;i<12;++i) {
        int v=mul(factor,raw?undual[1<<i]:1<<i);
        if (dual) v=dual_bits(v);
        for (int j=0;j<12;++j) if ((v>>j)&1) bit_xor(dst+j,src+i);
    }
}

void fft_leaves() {
    for (int i=0;i<period;++i)
        classical_scale(12*(period+i),12*i,pw(2,(period-i)%period),true);
}
constexpr int radices[]={13,7,5,3,3};
void fft_level_node(int level,int depth,int stride,int offset,int size,int root) {
    const int radix=radices[depth], sub=size/radix;
    if (depth!=level) {
        for (int r=0;r<radix;++r)
            fft_level_node(level,depth+1,stride*radix,offset+stride*r,sub,pw(root,radix));
        return;
    }
    const int bank=6-depth, child=bank-1;
    for (int j=0;j<size;++j)
        for (int r=0;r<radix;++r)
            classical_scale(
                12*(bank*period+offset+stride*j),
                12*(child*period+offset+stride*(radix*(j%sub)+r)),
                pw(root,j*r),false,depth==0);
}

const vector<Vec>& lagrange(int len) {
    static map<int,vector<Vec>> cache;
    if (cache.count(len)) return cache.at(len);
    Vec all{1};
    for (int x=0;x<len;++x) {
        Vec next(all.size()+1);
        for (size_t j=0;j<all.size();++j) {next[j]^=mul(x,all[j]);next[j+1]^=all[j];}
        all=std::move(next);
    }
    vector<Vec> rows;
    for (int x=0;x<len;++x) {
        Vec q(len);q.back()=1;
        for (int j=len-2;j>=0;--j) q[j]=all[j+1]^mul(x,q[j+1]);
        int value=0;
        for (int j=len-1;j>=0;--j) value=mul(value,x)^q[j];
        assert(value);
        for (auto& t:q) t=mul(t,pw(value,4094));
        rows.push_back(std::move(q));
    }
    return cache.emplace(len,std::move(rows)).first->second;
}

// Transposed middle product for an in-place triangular shear.
void cross(const Vec& coefficients,const Vec& lo,const Vec& hi,bool hmr) {
    int len=int(lo.size()+hi.size())-1;
    const auto& rows=lagrange(len);
    for (int z=0;z<len;++z) {
        const auto begin=tape.size();
        for (int j=0;j<len;++j) add_scaled(word(coefficients[j+1]),aux_a,rows[z][j]);
        for (int j=0;j<int(lo.size());++j)
            add_scaled(word(lo[j]),aux_b,pw(z,int(lo.size())-1-j));
        const auto ready=tape.size();
        if (hmr) {
            muladd(aux_a,aux_b,aux_c);
            for (int i=0;i<int(hi.size());++i) add_scaled(aux_c,word(hi[i]),pw(z,i));
            trace_reset_product(aux_a,aux_b,aux_c);
        } else {
            const size_t multiply=tape.size();
            muladd(aux_a,aux_b,aux_c);
            const auto product=tape.size();
            for (int i=0;i<int(hi.size());++i) add_scaled(aux_c,word(hi[i]),pw(z,i));
            undo(multiply,product);
        }
        undo(begin,ready);
    }
}
void lower_block(const Vec& coefficients,const Vec& slots,bool inverse,
                 bool hmr,int diagonal=-1) {
    if (slots.size()==1) {
        if (diagonal<0) return;
        const Vec q=word(slots[0]);
        muladd(word(diagonal),q,aux_c);
        for (int i=0;i<12;++i) swap_q(q[i],aux_c[i]);
        muladd(aux_w,q,aux_c);
        return;
    }
    Vec lo(slots.begin(),slots.begin()+slots.size()/2);
    Vec hi(slots.begin()+slots.size()/2,slots.end());
    lower_block(coefficients,inverse?lo:hi,inverse,hmr,diagonal);
    cross(coefficients,lo,hi,hmr);
    lower_block(coefficients,inverse?hi:lo,inverse,hmr,diagonal);
}
Vec s_slots() { Vec s;for(int i=0;i<w;++i)s.push_back(2*i);return s; }
Vec d_slots() { Vec d{-1};for(int i=0;i<w;++i)d.push_back(2*i+1);return d; }
void numerator_to_moments() { lower_block(d_slots(),s_slots(),true,false); }
void phase_block(int b) {
    for (int i=0;i<w;++i)
        for (int j=0;j<12;++j)
            phase_if(24*i+j,12*(6*period+w*b+i)+j);
    Vec upper{-1};
    for (int j=w-1;j>=1;--j) upper.push_back(2*j-1);
    Vec slots=s_slots();
    reverse(slots.begin(),slots.end());
    lower_block(upper,slots,false,true,n-1);
    lower_block(d_slots(),s_slots(),true,true);
}

void write_columns(const string& prefix) {
    array<vector<U>,10> columns;
    vector<uint8_t> code;
    code.reserve(tape.size());
    L paid=0;
    for (const auto& g:tape) {
        code.push_back(g.op);
        const int arity=(g.op&48)>>4;
        if (arity==3) { columns[2].push_back(g.a);columns[3].push_back(g.b);columns[4].push_back(g.t); }
        if (arity==2) { columns[5].push_back(g.a);columns[6].push_back(g.b); }
        if (arity==1) columns[7].push_back(g.a);
        if (g.op&64) columns[8].push_back(g.op==0x50?g.b:g.a);
        if (g.op&128) columns[9].push_back(g.condition);
        if (arity==3) ++paid;
    }
    ofstream f(prefix,ios::binary);
    assert(f);
    scalar(f,L(code.size()));
    for (int i=2;i<=9;++i) scalar(f,L(columns[i].size()*sizeof(U)));
    f.write(reinterpret_cast<const char*>(code.data()),code.size());
    for (int i=2;i<=9;++i)
        f.write(reinterpret_cast<const char*>(columns[i].data()),columns[i].size()*sizeof(U));
    assert(f);
    cout<<tape.size()<<" "<<paid<<endl;
}
} // namespace

int main(int argc,char** argv) {
    if (argc!=4) return 2;
    const string stage=argv[1], file=argv[3];
    const int index=atoi(argv[2]);
    if (stage=="extract" && 0<=index && index<69) extract_pivot(index);
    else if (stage=="expand" && 0<=index && index<70 && index%2==0) expand_start(index);
    else if (stage=="fft" && index==5) fft_leaves();
    else if (stage=="fft" && 0<=index && index<5) fft_level_node(index,0,1,0,period,pw(2,period-1));
    else if (stage=="moments") numerator_to_moments();
    else if (stage=="scale") inverse12(word(n-1),aux_w,range(840,9));
    else if (stage=="phase" && 0<=index && index<period/w) phase_block(index);
    else return 2;
    x(888); x(888);
    tape.push_back({0x42,U(parity_bit)});
    tape.push_back({0x42,U(parity_bit)});
    write_columns(file);
}
