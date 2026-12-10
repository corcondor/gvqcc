"""Fuse guarded series products into one output word and erase by X-measurement.
Source: direct_transposed.cpp (17085402 raw-S exact decoder experiment).
The emitted operation is self-inverse on quantum data, including phase debt.
No host data, verifier seed, or selected input is used.
"""
from pathlib import Path
p=Path("direct_transposed.cpp")
s=p.read_text()
a=s.index("void invert_series(const Row& row)")
b=s.index("\nvoid contract(const Row& row)",a)
new=r'''
constexpr U series_coin=mask_bits+1,series_parity=mask_bits+13;
// Each region is an exact XOR into one target, and its own inverse.
// Include the comparator compute/erase so the mirrored macro can be replayed.
map<size_t,size_t> series_reverse;
L series_old_paid=0,series_new_paid=0,series_terms=0,series_updates=0;
void series_debt(const Vec& x,const Vec& y,const Vec& F){
    for(const auto& t:product_terms){
        auto u=select_bits(project(t[0],F),x),v=select_bits(t[1],y);
        if(u.empty()||v.empty())continue;
        clear_bit(series_parity);
        for(int i=0;i<12;i++)if(t[2]>>i&1)xor_bit(series_parity,series_coin+i);
        auto begin=tape.size();
        for(size_t i=1;i<u.size();i++)cx(u[i],u[0]);
        for(size_t i=1;i<v.size();i++)cx(v[i],v[0]);
        auto end=tape.size();
        tape.push_back({160,U(u[0]),U(v[0]),0,series_parity});
        undo(begin,end);
    }
}
void series_linear_debt(const Vec& a,const Vec& F){
    for(int i=0;i<12;i++)if(F[i]){
        clear_bit(series_parity);
        for(int j=0;j<12;j++)if(F[i]>>j&1)xor_bit(series_parity,series_coin+j);
        z_if(a[i],series_parity);
    }
}
void invert_series(const Row& row) {
    const auto& w=row.moment_order;
    int r=row.size();
    for(int stride:{2,4,16}){
        const auto F=basis_image(stride);
        for(int j=2*r-1;j>=stride;--j){
            int last=min(r,2*r-j),check=last==r?was_active:within;
            if(check==within)toggle_interval(1,last,within,row.borrow);
            const size_t begin=tape.size();
            // F_j = sum w[k]^stride w[j-stride*k], with w[0]=1.
            // Gate its entire 12-bit output once, instead of every summand.
            auto term=[&](int k,bool erase){
                int other=j-stride*k;
                if(!other){
                    if(erase)series_linear_debt(w[k],F);
                    else add_linear(w[k],bank_b,F);
                    return;
                }
                const auto& x=(k==other)?bank_a:w[k];
                if(k==other)add_scaled(w[k],bank_a,1);
                if(erase)series_debt(x,w[other],F);
                else bilinear(x,F,w[other],identity,bank_b);
                if(k==other)add_scaled(w[k],bank_a,1);
            };
            for(int k=1;k<=j/stride;k++)term(k,false);
            copy_selected(bank_b,w[j],check);
            for(int i=0;i<12;i++)tape.push_back({80,U(bank_b[i]),0,series_coin+U(i)});
            for(int k=1;k<=j/stride;k++)term(k,true);
            clear_bit(series_parity);
            for(int i=0;i<12;i++)clear_bit(series_coin+i);
            const size_t end=tape.size();
            // The comparator stays outside the region and is inverted normally.
            assert(series_reverse.emplace(end,begin).second);
            for(int k=1;k<=j/stride;k++){
                int other=j-stride*k;
                series_old_paid+=24+(other?42:0);
                series_new_paid+=other?42:0;
                series_terms++;
            }
            series_new_paid+=12;series_updates++;
            if(check==within)toggle_interval(1,last,within,row.borrow);
        }
    }
}
void undo_rational(size_t begin,size_t end){
    size_t i=end;
    while(i>begin){
        auto it=series_reverse.find(i);
        if(it!=series_reverse.end()){
            auto first=it->second;
            assert(first>=begin&&first<i);
            for(size_t k=first;k<i;k++){Gate g=tape[k];tape.push_back(g);}
            i=first;
        }else{
            Gate g=tape[--i];
            assert(g.op!=80&&!(g.op&128)&&!(g.op&64));
            tape.push_back(g);
        }
    }
}
'''
s=s[:a]+new+s[b:]
assert s.count("undo(start,decoded);")==1
s=s.replace("undo(start,decoded);","undo_rational(start,decoded);")
assert s.count("write_kernel(argv[1],mask_bits+7);")==1
s=s.replace("write_kernel(argv[1],mask_bits+7);",'''cerr << "series_old_paid_per_direction=" << series_old_paid
         << " series_new_paid_per_direction=" << series_new_paid
         << " terms=" << series_terms << " updates=" << series_updates << "\\n";
    write_kernel(argv[1],mask_bits+14);''')
Path("measured_series.cpp").write_text("#include <map>\n"+s)
