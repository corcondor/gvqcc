// SPDX-License-Identifier: Apache-2.0
// Raw Laurent chart and direct, scalar Wronskian adjoint on GF(4096)^*.
#include "inverse12.hpp"
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

namespace {
constexpr int length = 70, cap = 35, period = 4095, mask_size = 12*period;
constexpr int width = 889, enable = 888, select_flag = 886, flag = 887;
constexpr int outcomes = mask_size, condition = mask_size+12;
const Vec A = range(840,12), B = range(852,12), C = range(864,12), T = range(876,12);
const Vec cursor = range(876,6);
const Vec ident = basis_image(1), squared = basis_image(2);
const Vec borrow9 = range(864,9);
Vec word(int i) { return range(12*i,12); }
Vec lead(int i) { return word(2*i); }
Vec payload(int i) { return word(2*i+1); }

Vec scalar_map(int c, const Vec& base = ident) {
    Vec r;
    for (int v : base) r.push_back(mul(v,c));
    return r;
}
void add(const Vec& src, const Vec& dst, const Vec& map = ident) {
    for (int i = 0; i < int(src.size()); ++i)
        for (int j : select_bits(map[i],dst)) cx(src[i],j);
}
void add_product(const Vec& a, const Vec& b, const Vec& out,
                 const Vec& la = ident, const Vec& lb = ident) {
    bilinear(a,la,b,lb,out);
}
void mask(const Vec& src, const Vec& dst, int control) {
    assert(src.size()==dst.size());
    for (int i=0; i<int(src.size()); ++i) cc(control,src[i],dst[i]);
}
void swap_word(const Vec& a, const Vec& b, int control) {
    for (int i=0; i<12; ++i) cswap(control,a[i],b[i]);
}
void swap_word(const Vec& a, const Vec& b) {
    for (int i=0; i<12; ++i) tape.push_back({0x22,U(a[i]),U(b[i])});
}
Vec borrow_for(const Vec& controls, int dest) {
    array<bool,width> used{};
    used[dest] = true;
    for (int x : controls) {
        assert(!used[x]);
        used[x] = true;
    }
    Vec out;
    for (int q = 0; int(out.size())+2<int(controls.size()); ++q) {
        assert(q<840);
        if (!used[q]) out.push_back(q);
    }
    return out;
}
void selected(Vec one, Vec zero, int dst) {
    for (int q : zero) x(q);
    one.insert(one.end(),zero.begin(),zero.end());
    mcx(one,dst,borrow_for(one,dst));
    for (int q : zero) x(q);
}
void append_bits(Vec& dest, const Vec& from) {
    dest.insert(dest.end(),from.begin(),from.end());
}
void cursor_controls(int value, Vec& yes, Vec& no) {
    for (int i=0; i<6; ++i)
        ((value>>i&1)?yes:no).push_back(cursor[i]);
}
void cursor_eq(int value, Vec yes, Vec no, int dst) {
    cursor_controls(value,yes,no);
    selected(std::move(yes),std::move(no),dst);
}

void scale_suffix(int p) {
    for (int j=p+1; j<length; ++j) {
        const Vec v=word(j);
        add_product(v,B,C);
        swap_word(v,C,enable);
        add_product(v,A,C);
    }
}
void reciprocal(int p) {
    // H^255 = 1/H mod z^70, using descending updates for H^3, H^15 and H^255.
    mask(word(p),A,enable);
    inverse12(A,B,borrow9);
    scale_suffix(p);
    for (int power : {2,4,16}) {
        const Vec frobenius=basis_image(power);
        for (int i=length-p-1; i>=power; --i) {
            for (int j=1; j<=i/power; ++j) {
                const Vec src=word(p+j);
                mask(src,C,enable);
                if (i==power*j) add(C,word(p+i),frobenius);
                else add_product(C,word(p+i-power*j),word(p+i),frobenius);
                mask(src,C,enable);
            }
        }
    }
    scale_suffix(p);
    add(A,word(p)); add(B,word(p));
    inverse12(B,A,borrow9);
    mask(word(p),B,enable);
}

void repack(int start, int k) {
    // 0^(k-1), lead, q[k-1],...,q[0] -> pairs (marker, q[j]).
    Vec order;
    for (int j=0; j<k; ++j) {
        order.push_back(j);
        order.push_back(2*k-1-j);
    }
    Vec now=range(0,2*k);
    for (int j=0; j<2*k; ++j) {
        const int to=int(find(now.begin()+j,now.end(),order[j])-now.begin());
        if (to!=j) {
            swap_word(word(2*start+j),word(2*start+to),select_flag);
            swap(now[j],now[to]);
        }
    }
}
void update_cursor(int old, int next) {
    // Transpose two six-bit addresses only on enable, via an affine conjugation.
    const int diff=old^next, pivot=countr_zero(unsigned(diff));
    int value=old;
    const size_t begin=tape.size();
    for (int j=0; j<6; ++j) if (j!=pivot && (diff>>j&1)) {
        cx(cursor[pivot],cursor[j]);
        if (old>>pivot&1) value^=1<<j;
    }
    const size_t ready=tape.size();
    Vec yes{enable}, no;
    for (int j=0; j<6; ++j) if (j!=pivot)
        ((value>>j&1)?yes:no).push_back(cursor[j]);
    selected(yes,no,cursor[pivot]);
    undo(begin,ready);
}
void extract(int p) {
    const int first=max(0,p+1-cap), last=p/2;
    // Earlier eligible raw words have already been tested and were zero.
    for (int start=first; start<=last; ++start) {
        cursor_eq(start,{}, {},enable);
        cursor_eq(start,{},word(p),enable);
    }
    reciprocal(p);
    for (int start=first; start<=last; ++start) {
        const int k=p+1-2*start;
        cursor_eq(start,{enable},{},select_flag);
        repack(start,k);
        cursor_eq(start,{enable},{},select_flag);
    }
    for (int start=first; start<=last; ++start) update_cursor(start,p+1-start);
    // The last two block ends identify p = previous end + new end - 1.
    for (int start=first; start<=last; ++start) {
        const int next=p+1-start;
        Vec no;
        for (int j=start; j<next-1; ++j) append_bits(no,lead(j));
        cursor_eq(next,{},no,enable);
        if (start>0) {
            append_bits(no,lead(start-1));
            cursor_eq(next,{},no,enable);
        }
    }
}
template<class Body>
void last_marker(int lo, int hi, int f, int depth, const Body& body) {
    if (hi-lo==1) { body(lo,f); return; }
    const int mid=(lo+hi)/2, next=840+depth;
    last_marker(mid,hi,f,depth+1,body);
    Vec no;
    for (int j=mid; j<hi; ++j) append_bits(no,lead(j));
    const size_t begin=tape.size();
    selected({f},no,next);
    const size_t ready=tape.size();
    last_marker(lo,mid,next,depth+1,body);
    undo(begin,ready);
}
void clear_cursor() {
    x(enable);
    last_marker(0,cap,enable,0,[](int j, int f) {
        selected({f},{},flag);
        selected({f},lead(j),flag);
        for (int i=0; i<6; ++i) if ((j+1)>>i&1) cx(flag,cursor[i]);
        selected({f},lead(j),flag);
        selected({f},{},flag);
    });
    x(enable);
}

// Clean a temporary AND in X and cancel its random relative phase.
void erase_and(int a, int b, int out, int cb) {
    tape.push_back({0x50,U(out),U(cb)});
    tape.push_back({0xA0,U(a),U(b),0,U(cb)});
    tape.push_back({0x40,U(cb)});
}
void erase_mask(const Vec& source,const Vec& dest,int cn) {
    for (int j=0; j<int(dest.size()); ++j) erase_and(cn,source[j],dest[j],outcomes+j);
}
void hmr_zero(const Vec& q, int result, const Vec& work, bool erase) {
    assert(q.size()==12 && work.size()>=10);
    for (int b : q) x(b);
    cc(q[0],q[1],work[0]);
    for (int j=1; j<10; ++j) cc(work[j-1],q[j+1],work[j]);
    if (erase) erase_and(work[9],q[11],result,outcomes);
    else cc(work[9],q[11],result);
    for (int j=9; j>=1; --j) erase_and(work[j-1],q[j+1],work[j],outcomes);
    erase_and(q[0],q[1],work[0],outcomes);
    for (int b : q) x(b);
}
void conditional_scale_add(const Vec& src,const Vec& dest,int control,const Vec& map) {
    // Conjugate the source so each controlled output bit costs one CCX.
    const auto begin=tape.size();
    // The tower helper indexes a truth table. Here only 12 basis columns exist.
    Vec rows(12);
    for (int i=0; i<12; ++i) for (int j=0; j<12; ++j)
        rows[i] |= ((map[j]>>i)&1)<<j;
    vector<pair<int,int>> ops;
    auto rowadd=[&](int a,int b){ rows[b]^=rows[a]; ops.emplace_back(a,b); };
    for (int i=0; i<12; ++i) {
        int pivot=i;
        while (pivot<12 && !(rows[pivot]>>i&1)) ++pivot;
        assert(pivot<12);
        if (pivot!=i) { rowadd(pivot,i); rowadd(i,pivot); rowadd(pivot,i); }
        for (int j=0; j<12; ++j) if (i!=j && (rows[j]>>i&1)) rowadd(i,j);
    }
    for (auto it=ops.rbegin(); it!=ops.rend(); ++it) cx(src[it->first],src[it->second]);
    const auto ready=tape.size();
    mask(src,dest,control);
    undo(begin,ready);
}
void prepare_polynomials(int point, bool inverse) {
    // h[j] is the Horner suffix of its parity, with base point^2.
    // Marker flags occupy only otherwise empty projective state during this pass.
    const Vec work=range(875,10);
    for (int j=0; j<cap; ++j) hmr_zero(lead(j),840+j,work,false);
    const Vec scale = scalar_map(mul(point,point));
    for (int k=0; k<cap-1; ++k) {
        const int j=inverse ? k : cap-2-k;
        conditional_scale_add(lead(j+1),payload(j),840+j,scale);
        if (j+2<cap) {
            cc(840+j,841+j,enable);
            conditional_scale_add(payload(j+2),payload(j),enable,scale);
            erase_and(840+j,841+j,enable,outcomes);
        }
    }
    for (int j=0; j<cap; ++j) hmr_zero(lead(j),840+j,work,true);
}
void apply_shear(int j,int point,int start) {
    const Vec u=payload(j),v=lead(j);
    const bool has_next=j+1<cap;
    Vec masked=range(876,10);
    masked.push_back(enable);
    // Q'(point) = lead(j) at the end slot, h[j+1] elsewhere.
    // Hold its selector until the temporary change of lead(j) has been reversed.
    if (has_next) {
        hmr_zero(v,select_flag,masked,false);
        mask(payload(j+1),v,select_flag);
    }
    add(v,u,scalar_map(point)); // Q(point)
    if (start<0) {
        add_product(u,B,A);
        add_product(v,B,C,ident,squared);
    } else {
        mask(subvec(B,0,11),masked,start);
        const Vec truncated=subvec(ident,0,11);
        add_product(u,masked,A,ident,truncated);
        add_product(v,masked,C,ident,subvec(squared,0,11));
        erase_mask(B,masked,start);
        cc(start,B.back(),masked[0]);
        conditional_scale_add(u,A,masked[0],scalar_map(1<<11));
        conditional_scale_add(v,C,masked[0],scalar_map(squared.back()));
        erase_and(start,B.back(),masked[0],outcomes);
    }
    add(v,u,scalar_map(point));
    if (has_next) {
        mask(payload(j+1),v,select_flag);
        hmr_zero(v,select_flag,masked,true);
    }
}
void apply_row(int point, bool inverse) {
    auto stage=[&](int j) {
        const Vec work=range(876,10);
        if (j>0) {
            hmr_zero(lead(j-1),flag,work,false);
            x(flag);
        }
        if (inverse) {
            if (j>0) swap_word(A,B,flag);
            else swap_word(A,B);
        }
        apply_shear(j,point,j>0?flag:-1);
        if (!inverse) {
            if (j>0) swap_word(A,B,flag);
            else swap_word(A,B);
        }
        if (j>0) {
            x(flag);
            hmr_zero(lead(j-1),flag,work,true);
        }
    };
    auto trailing_swap=[&]() {
        // If there is padding, the fictitious first padding block has Q=0.
        // The extra swap cancels that block, including on an all-zero input.
        const Vec work=range(876,10);
        hmr_zero(lead(cap-1),flag,work,false);
        swap_word(A,B,flag);
        hmr_zero(lead(cap-1),flag,work,true);
    };
    if (inverse) trailing_swap();
    for (int i=0; i<cap; ++i) stage(inverse?cap-1-i:i);
    if (!inverse) trailing_swap();
}
void bit_xor(int dst,int src) { tape.push_back({0xC2,U(dst),0,0,U(src)}); }
void bit_clear(int dst) { tape.push_back({0x40,U(dst)}); }
void weighted_read(int index,int point) {
    // Raw E is in the binary trace-dual ABI. On a support point B=0,
    // C is the Wronskian and B is clean workspace. Off support the phase is masked.
    hmr_zero(B,enable,range(876,10),false);
    const Vec scale=scalar_map(pw(point,4094));
    auto emit_phase=[&]() {
        for (int i=0; i<12; ++i) {
            for (int j : select_bits(scale[i],range(12*index,12))) bit_xor(condition,j);
            tape.push_back({0xA0,U(enable),U(A[i]),0,U(condition)});
            bit_clear(condition);
        }
    };
    emit_phase();
    inverse12(C,A,subvec(B,0,9));
    emit_phase();
    inverse12(C,A,subvec(B,0,9));
    hmr_zero(B,enable,range(876,10),true);
}
void phase_point(int index) {
    const int point=pw(2,index);
    prepare_polynomials(point,false);
    x(B[0]); // row (0,1), with W=0
    apply_row(point,false);
    weighted_read(index,point);
    apply_row(point,true);
    x(B[0]);
    prepare_polynomials(point,true);
}

void write_columns(ostream& out) {
    array<vector<U>,10> columns;
    vector<uint8_t> code;
    code.reserve(tape.size());
    for (const Gate& g : tape) {
        code.push_back(g.op);
        const int arity=(g.op&48)>>4;
        if (arity==3) { columns[2].push_back(g.a); columns[3].push_back(g.b); columns[4].push_back(g.t); }
        if (arity==2) { columns[5].push_back(g.a); columns[6].push_back(g.b); }
        if (arity==1) columns[7].push_back(g.a);
        if (g.op&64) columns[8].push_back(g.op==0x50 ? g.b : g.a);
        if (g.op&128) columns[9].push_back(g.condition);
    }
    auto write_size=[&](L v){ out.write(reinterpret_cast<const char*>(&v),sizeof(v)); };
    write_size(code.size());
    for (int i=2; i<=9; ++i) write_size(columns[i].size()*sizeof(U));
    out.write(reinterpret_cast<const char*>(code.data()),code.size());
    for (int i=2; i<=9; ++i)
        out.write(reinterpret_cast<const char*>(columns[i].data()),columns[i].size()*sizeof(U));
    assert(out);
}
void dispatch(const string& stage,int index) {
    tape.clear();
    if (stage=="extract" && index>=0 && index<69) extract(index);
    else if (stage=="point" && index>=0 && index<period) phase_point(index);
    else if (stage=="cursor") clear_cursor();
    else throw invalid_argument("unknown stage or index");
    x(888); x(888);
    tape.push_back({0x42,U(condition)});
    tape.push_back({0x42,U(condition)});
    write_columns(cout);
}
} // namespace

int main() {
#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    string stage;
    int index;
    while (cin>>stage>>index) {
        dispatch(stage,index);
        cout.flush();
    }
}
