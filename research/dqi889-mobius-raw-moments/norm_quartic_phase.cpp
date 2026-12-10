// SPDX-License-Identifier: Apache-2.0
// Coherent count-four phase from signed moments on one public norm class.
#include "inverse12.hpp"

namespace {
constexpr int mask_bits=4095*12;
constexpr int outcome=mask_bits, parity=outcome+12;
constexpr int enabled=648;
const Vec count=range(420,6);
const Vec s=range(426,12), r=range(438,12); // s=p1, r=p3+s^3 after preparation
const Vec A=range(498,12), B=range(510,12), C=range(522,6);
const Vec test_word=range(576,12), deriv=range(588,12), value=range(600,12);
const Vec inv12=range(612,12), masked=range(624,12);
const Vec scratch=range(636,12), inverse_work=range(649,9);
const Vec cube=range(660,6), seventh=range(666,6), thirty_first=range(672,6), copy_w=range(678,6);
const Vec one=basis_image(1), squared=basis_image(2), conjugate=basis_image(64);
const Tower& K() { static const auto extension=tower(12); return extension; }

Vec moment(int i) { return range(450+12*i,12); }
Vec weighted_moment(int i) {
    if (i<4) return moment(i);
    if (i<6) return range(426+12*(i-4),12);
    return range(688+12*(i-6),12);
}
Vec numerator(int i) { return range(528+12*i,12); }
Vec columns6(int power) {
    Vec out;
    for (int i=0;i<6;++i) out.push_back(powerF(1<<i,power,6));
    return out;
}
Vec field_basis() {
    Vec out;
    for (int i=0;i<6;++i) out.push_back(K().from[1<<i]);
    return out;
}
int conjugate64(int z) { return pw(z,64); }
int reciprocal(int z) { return pw(z,4094); }
Vec field_table(int factor) {
    Vec out(4096);
    for (int j=0;j<4096;++j) out[j]=mul(j,factor);
    return out;
}
template<class F>
void linear_add(const Vec& src,const Vec& dst,const F& image) {
    for (int i=0;i<int(src.size());++i)
        for (int q:select_bits(image(i),dst)) cx(src[i],q);
}

void bit_xor(int dst,int src) { tape.push_back({0xC2,U(dst),0,0,U(src)}); }
void bit_clear(int cb) { tape.push_back({0x40,U(cb)}); }
void measure_x(int q,int cb) { tape.push_back({0x50,U(q),U(cb)}); }
void cz_if(int a,int b,int cb) { tape.push_back({0xA0,U(a),U(b),0,U(cb)}); }

void erase_and(int dst,int a,int b) {
    measure_x(dst,outcome);
    cz_if(a,b,outcome);
    bit_clear(outcome);
}
void product_phase(const Vec& left,const Vec& right,int output_form,int public_start) {
    if (left.empty() || right.empty() || !output_form) return;
    for (int j=0;j<12;++j) if (output_form>>j&1) bit_xor(parity,public_start+j);
    const size_t start=tape.size();
    for (size_t j=1;j<left.size();++j) cx(left[j],left[0]);
    for (size_t j=1;j<right.size();++j) cx(right[j],right[0]);
    const size_t ready=tape.size();
    cz_if(left[0],right[0],parity);
    undo(start,ready);
    bit_clear(parity);
}

template<size_t M,class OutMap>
void product_tensor(const Vec& a,const Vec& b,const Vec& am,const Vec& bm,
                    const Vec& out,const int (&terms)[M][3],const OutMap& map,
                    bool pay,bool correct,int port) {
    for (const auto& term:terms) {
        const auto left=select_bits(project(term[0],am),a);
        const auto right=select_bits(project(term[1],bm),b);
        const int code=map(term[2]);
        if (left.empty() || right.empty() || !code) continue;
        if (correct) {
            product_phase(left,right,code,port);
        } else if (pay) {
            const size_t start=tape.size();
            for (size_t j=1;j<left.size();++j) cx(left[j],left[0]);
            for (size_t j=1;j<right.size();++j) cx(right[j],right[0]);
            const size_t ready=tape.size();
            multiout({left[0],right[0]},select_bits(code,out));
            undo(start,ready);
        }
    }
}
void measure_word(const Vec& w) {
    for (int j=0;j<int(w.size());++j) measure_x(w[j],outcome+j);
}
void clear_word_coins(int width) {
    for (int j=0;j<width;++j) bit_clear(outcome+j);
}
void linear_phase(const Vec& source,const Vec& map) {
    for (int i=0;i<int(source.size());++i) {
        for (int bit:select_bits(map[i],range(outcome,12))) bit_xor(parity,bit);
        tape.push_back({0x90,U(source[i]),0,0,U(parity)});
        bit_clear(parity);
    }
}
void squared_word(const Vec& source,const Vec& dest,bool erase) {
    if (erase) linear_phase(source,squared);
    else linear_add(source,dest,[](int i){return squared[i];});
}
void tensor12(const Vec& left,const Vec& right,const Vec& dest,bool erase) {
    if (left==right) squared_word(left,dest,erase);
    else product_tensor(left,right,one,one,dest,product_terms,
                        [](int z){return z;},!erase,erase,outcome);
}

struct Product {
    Vec left,right,left_map,right_map;
};
vector<Product> numerator_terms(int j) {
    vector<Product> ts;
    ts.push_back({A,moment(3-j),one,one});
    if (j<=2) ts.push_back({B,moment(2-j),one,one});
    if (j<=1) ts.push_back({C,moment(1-j),field_basis(),one});
    if (j==0) ts.push_back({B,moment(0),conjugate,one});
    return ts;
}
void numerator_words(bool erase) {
    for (int j=0;j<4;++j) {
        auto n=numerator(j);
        if (erase) measure_word(n);
        for (const auto& v:numerator_terms(j))
            product_tensor(v.left,v.right,v.left_map,v.right_map,n,product_terms,
                           [](int code){return code;},!erase,erase,outcome);
        if (erase) clear_word_coins(12);
    }
}

void norm_add(const Vec& w) {
    const size_t start=tape.size();
    linear_add(w,scratch,[](int i){return K().to[1<<i];});
    const size_t ready=tape.size();
    const Vec lo=subvec(scratch,0,6), hi=subvec(scratch,6,6);
    linear_add(lo,C,[](int i){return powerF(1<<i,2,6);});
    linear_add(hi,C,[](int i){return multiplyF(K().delta,powerF(1<<i,2,6),6);});
    smul(lo,hi,C,t6);
    undo(start,ready);
}
void put_gauge(int lift) {
    linear_transform(s,field_table(reciprocal(lift)));
    linear_transform(r,field_table(reciprocal(pw(lift,3))));
    for (int j=0;j<4;++j) linear_transform(moment(j),field_table(reciprocal(pw(lift,j+1))));
    const size_t start=tape.size();
    linear_add(s,scratch,[](int i){return pw(1<<i,2);});
    const size_t ready=tape.size();
    bilinear(s,one,scratch,one,r);
    undo(start,ready);
    // A = conjugate(Delta), B = s*A, C = norm(s)+norm(r).
    linear_add(s,A,[](int i){return pw(1<<i,128);});
    bilinear(s,one,r,conjugate,A);
    bilinear(s,one,A,one,B);
    norm_add(s);
    norm_add(r);
}

// Cofactors of the four-row Hankel matrix on eight weighted local moments.
const Vec gauge_scale=range(760,12);
using Pair = pair<int,int>;
Vec cofactor(int slot) { return range(712+12*slot,12); }

map<Pair,Vec> minor_layout() {
    Vec pool=range(772,117);
    for (int q=576;q<664;++q) if (q!=enabled) pool.push_back(q);
    map<Pair,Vec> result;
    for (int j=0;j<7;++j) for (int i=0;i<j;++i) {
        if (!(j<5 || i>=2)) continue;
        const int start=12*int(result.size());
        result.emplace(Pair{i,j},subvec(pool,start,12));
    }
    assert(12*result.size()==pool.size());
    return result;
}
void hankel_minors(const map<Pair,Vec>& plane,bool erase) {
    for (const auto& [ij,word]:plane) {
        const auto [i,j]=ij;
        if (erase) measure_word(word);
        tensor12(weighted_moment(i),weighted_moment(j+1),word,erase);
        tensor12(weighted_moment(j),weighted_moment(i+1),word,erase);
        if (erase) clear_word_coins(12);
    }
}
void hankel_cofactors(const map<Pair,Vec>& plane,bool erase) {
    const Vec picks{4,3,2,0};
    for (int slot=0;slot<4;++slot) {
        Vec columns;
        for (int i=0;i<5;++i) if (i!=picks[slot]) columns.push_back(i);
        const auto target=cofactor(slot);
        if (erase) measure_word(target);
        for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
            Vec rest;
            for (int k=0;k<4;++k) if (k!=i && k!=j) rest.push_back(columns[k]);
            tensor12(plane.at({columns[i],columns[j]}),
                     plane.at({rest[0]+2,rest[1]+2}),target,erase);
        }
        if (erase) clear_word_coins(12);
    }
}
void weighted_gauge(bool erase) {
    const auto plane=minor_layout();
    auto scale=[&](bool clean) {
        // sqrt(conjugate(d0*d4)), computed into the gauge bank.
        if (clean) measure_word(gauge_scale);
        product_tensor(cofactor(3),cofactor(0),one,one,gauge_scale,product_terms,
                       [](int z){return pw(z,32);},!clean,clean,outcome);
        if (clean) clear_word_coins(12);
    };
    auto coeffs=[&](bool clean) {
        for (int j=0;j<3;++j) {
            const Vec dst=j==0?A:j==1?B:C;
            if (clean) measure_word(dst);
            product_tensor(gauge_scale,cofactor(j),one,one,dst,product_terms,
                           [j](int z){return j==2?K().to[z]&63:z;},!clean,clean,outcome);
            if (clean) clear_word_coins(int(dst.size()));
        }
    };
    if (!erase) {
        hankel_minors(plane,false);
        hankel_cofactors(plane,false);
        hankel_minors(plane,true);
        scale(false);
        coeffs(false);
    } else {
        coeffs(true);
        scale(true);
        hankel_minors(plane,false);
        hankel_cofactors(plane,true);
        hankel_minors(plane,true);
    }
}

struct AndGate { int x,y,z; };
vector<AndGate> and_chain(const Vec& controls,const Vec& work,int last) {
    assert(controls.size()>=2 && work.size()+2>=controls.size());
    vector<AndGate> chain;
    for (int j=1;j<int(controls.size());++j) {
        const int a=j==1 ? controls[0] : work[j-2];
        const int t=j+1==int(controls.size()) ? last : work[j-1];
        cc(a,controls[j],t);
        chain.push_back({a,controls[j],t});
    }
    return chain;
}
void erase_chain(const vector<AndGate>& chain) {
    for (auto it=chain.rbegin();it!=chain.rend();++it) erase_and(it->z,it->x,it->y);
}
void mask_word(const Vec& source,const Vec& target,int on) {
    for (int i=0;i<int(source.size());++i) cc(on,source[i],target[i]);
}
void release_mask(const Vec& source,const Vec& target,int on) {
    for (int i=0;i<int(source.size());++i) erase_and(target[i],on,source[i]);
}
void inverse_six(bool erase) {
    // W^3, W^7, W^31. Squaring the last word gives the totalized inverse W^62.
    const auto w=subvec(deriv,0,6);
    const auto normal=columns6(1), square=columns6(2), fourth=columns6(4);
    auto step=[&](const Vec& x,const Vec& y,const Vec& xm,const Vec& ym,const Vec& z) {
        if (erase) measure_word(z);
        product_tensor(x,y,xm,ym,z,t6,[](int v){return v;},!erase,erase,outcome);
        if (erase) clear_word_coins(6);
    };
    if (!erase)
        for (int j=0;j<6;++j) cx(w[j],copy_w[j]);
    if (erase) step(seventh,cube,fourth,normal,thirty_first);
    if (erase) step(cube,w,square,normal,seventh);
    step(w,copy_w,normal,square,cube);
    if (!erase) step(cube,w,square,normal,seventh);
    if (!erase) step(seventh,cube,fourth,normal,thirty_first);
    if (erase)
        for (int j=0;j<6;++j) cx(w[j],copy_w[j]);
}

void read_point(int label,int y,bool small) {
    const int yi=reciprocal(y);
    const auto z=small ? subvec(test_word,0,6) : test_word;
    const auto w=small ? subvec(deriv,0,6) : deriv;
    const size_t maps=tape.size();
    const auto pack=[&](int v) {return small ? K().to[v]&63 : v;};
    linear_add(A,z,[&](int i){
        const int v=mul(1<<i,pw(y,2));
        return pack(v^conjugate64(v));});
    linear_add(B,z,[&](int i){
        const int v=mul(1<<i,y);
        return pack(v^conjugate64(v));});
    linear_add(C,z,[&](int i){return small ? 1<<i : K().from[1<<i];});
    linear_add(B,w,[&](int i){
        const int v=mul(1<<i,y);
        return pack(v^conjugate64(v));});
    for (int i=0;i<4;++i)
        linear_add(numerator(i),value,[&](int b){
            const int factor=(i<2?pw(yi,2-i):pw(y,i-2));
            const int v=mul(1<<b,factor);
            return small ? K().to[v] : v;});
    const size_t after_maps=tape.size();
    for (int q:z) x(q);
    Vec controls{enabled};
    controls.insert(controls.end(),z.begin(),z.end());
    const int on=658;
    const auto root=and_chain(controls,scratch,on);

    if (small) {
        inverse_six(false);
        const auto cut=subvec(masked,0,6);
        mask_word(thirty_first,cut,on);
        for (int half=0;half<2;++half)
            product_tensor(subvec(value,6*half,6),cut,columns6(1),columns6(2),{},t6,
                           [half](int z){return K().from[z<<(6*half)];},
                           false,true,12*label);
        release_mask(thirty_first,cut,on);
        inverse_six(true);
    } else {
        const size_t start=tape.size();
        inverse12(w,inv12,inverse_work);
        const size_t after=tape.size();
        mask_word(inv12,masked,on);
        product_tensor(value,masked,one,one,{},product_terms,[](int z){return z;},
                       false,true,12*label);
        release_mask(inv12,masked,on);
        undo(start,after);
    }
    erase_chain(root);
    for (int q:z) x(q);
    undo(maps,after_maps);
}

void phase(int klass,bool small,bool weighted) {
    for (int j=0;j<6;++j) if (j!=2) x(count[j]);
    const auto guard=and_chain(count,range(684,4),enabled);
    const size_t start=tape.size();
    const int lift=pw(2,klass);
    if (weighted) {
        for (int j=0;j<8;++j)
            linear_transform(weighted_moment(j),field_table(reciprocal(pw(lift,j+1))));
        weighted_gauge(false);
    } else put_gauge(lift);
    const size_t gauged=tape.size();
    numerator_words(false);
    for (int j=0;j<65;++j)
        read_point(klass+63*j,pw(2,63*j),small);
    numerator_words(true);
    if (weighted) {
        weighted_gauge(true);
        for (int j=7;j>=0;--j)
            linear_transform(weighted_moment(j),field_table(pw(lift,j+1)));
    } else undo(start,gauged);
    erase_chain(guard);
    for (int j=0;j<6;++j) if (j!=2) x(count[j]);
}

void write_columns(ostream& out) {
    array<vector<U>,10> columns;
    vector<uint8_t> code;
    for (const Gate& g:tape) {
        code.push_back(g.op);
        const int arity=(g.op&48)>>4;
        if (arity==3){ columns[2].push_back(g.a); columns[3].push_back(g.b); columns[4].push_back(g.t); }
        if (arity==2){ columns[5].push_back(g.a); columns[6].push_back(g.b); }
        if (arity==1) columns[7].push_back(g.a);
        if (g.op&64) columns[8].push_back(g.op==0x50?g.b:g.a);
        if (g.op&128) columns[9].push_back(g.condition);
    }
    auto size=[&](L n){out.write(reinterpret_cast<const char*>(&n),sizeof(n));};
    size(code.size());
    for (int i=2;i<=9;++i) size(columns[i].size()*sizeof(U));
    out.write(reinterpret_cast<const char*>(code.data()),code.size());
    for (int i=2;i<=9;++i)
        out.write(reinterpret_cast<const char*>(columns[i].data()),columns[i].size()*sizeof(U));
    assert(out);
    cout<<code.size()<<" "<<columns[2].size()<<endl;
}
}

int main(int argc,char** argv) {
    if (argc!=4) return 2;
    const string variant=argv[1];
    const int klass=atoi(argv[2]);
    const bool weighted=variant=="weighted-full" || variant=="weighted-subfield";
    const bool small=variant=="subfield" || variant=="weighted-subfield";
    if (klass<0 || klass>=63 || (!weighted && !small && variant!="full")) return 2;
    phase(klass,small,weighted);
    ofstream out(argv[3],ios::binary);
    write_columns(out);
}
