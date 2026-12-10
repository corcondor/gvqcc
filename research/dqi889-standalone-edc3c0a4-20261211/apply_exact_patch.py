"""Apply the exact edits used to generate edc3c0a4; run in work/restart/source."""
from pathlib import Path
import hashlib
p=Path('standalone.cpp')
s=Path('divisor_fraction.cpp').read_text()
old='''    for (int half = 0; half < 2; ++half)
        add_mask_phase(position,subvec(bank_a,6*half,6),normal,t6,
                       [&](int c) {return field.from[c << (6*half)];});
    undo(start,ready);'''
new='''    // Contract both GF64 components against the public mask before the
    // six quantum-controlled phase terms.  All the mask coefficients
    // are constants; the mask bits control only linear CX operations.
    const Vec dual=range(882,6);
    const size_t dual_start=tape.size();
    for(int j=0;j<6;++j) for(int h=0;h<2;++h) for(int i=0;i<6;++i){
        const int c=field.from[multiplyF(1<<i,1<<j,6)<<(6*h)];
        for(int k=0;k<12;++k) if((c>>k)&1)
            tape.push_back({161,U(bank_a[6*h+i]),U(dual[j]),0,U(12*position+k)});
    }
    const size_t dual_ready=tape.size();
    for(int j=0;j<6;++j) tape.push_back({48,U(is_root),U(dual[j]),U(normal[j])});
    undo(dual_start,dual_ready);
    undo(start,ready);'''
assert s.count(old)==1
s=s.replace(old,new)
a=s.index('void residue(const Row& row, int exponent) {')
b=s.index('\nvoid cosets(',a)
s=s[:a]+'''// HMR returns a fresh random outcome and phases by outcome times value.
// The immediately following CZ_IF repays exactly that phase.
void erase_and(int u,int v,int target) {
    tape.push_back({80,U(target),0,mask_bits,0});
    tape.push_back({160,U(u),U(v),0,mask_bits});
    clear_bit(mask_bits);
}
void root_flag_hmr(bool erase) {
    for(int q:bank_a) x(q);
    cc(bank_a[0],bank_a[1],bank_c[0]);
    for(int j=1;j<10;++j) cc(bank_c[j-1],bank_a[j+1],bank_c[j]);
    if(erase) erase_and(bank_c[9],bank_a[11],is_root);
    else cc(bank_c[9],bank_a[11],is_root);
    for(int j=9;j>=1;--j) erase_and(bank_c[j-1],bank_a[j+1],bank_c[j]);
    erase_and(bank_a[0],bank_a[1],bank_c[0]);
    for(int q:bank_a) x(q);
}
void residue(const Row& row, int exponent) {
    const int root=pw(2,exponent);
    const size_t start=tape.size();
    x(bank_a[0]);
    add_scaled(row.odd[0],bank_a,root);
    add_scaled(row.odd[1],bank_a,mul(root,root));
    const size_t root_ready=tape.size();
    root_flag_hmr(false);
    const size_t load=tape.size();
    add_scaled(row.even[0],bank_b,1);
    add_scaled(row.odd[0],bank_c,1);
    const size_t loaded=tape.size();
    apply_norm_phase((4095-exponent)%4095);
    undo(load,loaded);
    root_flag_hmr(true);
    undo(start,root_ready);
}
''' + s[b:]
s=s.replace('share_rotations_and_norm = argc == 3;','share_rotations_and_norm = true;\n    tape.reserve(125000000);')
p.write_text(s)
assert hashlib.sha256(p.read_bytes()).hexdigest()=="280defcb3447348ce56e2d092aa5acd049b3c1579c75211bff71d380c90e4a1a"
