// SPDX-License-Identifier: Apache-2.0
// Direct transposed public-mask contraction, without N*conj(D') materialization.
// Based on exact 000523bf rational-function decoder (same 17085402 short lineage).
constexpr U transpose_coins=mask_bits+1;
void repay_cz(int a,int b,U coin){tape.push_back({160,U(a),U(b),0,coin});}
void measured_erase_and(int a,int b,int z,U coin){
    tape.push_back({80,U(z),0,coin});repay_cz(a,b,coin);clear_bit(coin);
}
// Compute or erase root via clean ladder with measured cleanup.
// c is complemented on entry to ladder. 10 prefix CCX, one final CCX.
// For erase, HMR root and repay via last prefix and last input instead.
void root_measure(const Vec& c,const Vec& work,bool erase){
    assert(c.size()==12&&work.size()>=10);
    for(int q:c)x(q);
    cc(c[0],c[1],work[0]);
    for(int j=1;j<10;j++)cc(work[j-1],c[j+1],work[j]);
    if(erase)measured_erase_and(work[9],c[11],is_root,transpose_coins);
    else cc(work[9],c[11],is_root);
    for(int j=9;j>=1;j--)measured_erase_and(work[j-1],c[j+1],work[j],transpose_coins);
    measured_erase_and(c[0],c[1],work[0],transpose_coins);
    for(int q:c)x(q);
}
void transposed_norm_phase(int position){
    static const Tower field=tower(12);
    const Vec normal=range(876,6),work=range(882,3);
    const Vec lower=subvec(bank_c,0,6),upper=subvec(bank_c,6,6);
    const size_t start=tape.size();
    linear_transform(bank_c,field.to);
    anf(lower,normal,{},1,[](int x){return multiplyF(x,x,6);});
    anf(upper,normal,{},1,[&](int x){return multiplyF(field.delta,multiplyF(x,x,6),6);});
    smul(lower,upper,normal,t6);
    inplace_inverse64(normal,work);
    for(int i=0;i<6;i++)cx(upper[i],lower[i]);
    linear_transform(bank_c,field.from);
    const size_t ready=tape.size();
    // g = rootflag * Norm(D')^-1; 6 ANDs once for all bilinear terms.
    Vec g=subvec(bank_a,0,6);int tmp=bank_a[6];
    for(int i=0;i<6;i++)cc(is_root,normal[i],g[i]);
    for(const auto& term:product_terms){
        const auto u=select_bits(term[0],bank_c),v=select_bits(term[1],bank_b);
        // For each GF64 basis element, transpose multiplication of the
        // public mask to the scalar control. No field product register.
        for(int i=0;i<6;i++){
            U b=transpose_coins+i;clear_bit(b);
            int m=mul(term[2],field.from[1<<i]);
            for(int k=0;k<12;k++)if((m>>k)&1)xor_bit(b,12*position+k);
            cx_if(g[i],tmp,b);
        }
        size_t lo=tape.size();
        for(size_t j=1;j<u.size();j++)cx(u[j],u[0]);
        for(size_t j=1;j<v.size();j++)cx(v[j],v[0]);
        size_t hi=tape.size();
        phase(u[0],v[0],tmp);
        undo(lo,hi);
        for(int i=5;i>=0;i--){U b=transpose_coins+i;cx_if(g[i],tmp,b);clear_bit(b);}
    }
    for(int i=5;i>=0;i--)measured_erase_and(is_root,normal[i],g[i],transpose_coins);
    undo(start,ready);
}
void direct_residue(const Row& row,int exponent){
    int root=pw(2,exponent),position=(4095-exponent)%4095;
    auto p=[&](){x(bank_a[0]);add_scaled(row.odd[0],bank_a,root);add_scaled(row.odd[1],bank_a,mul(root,root));};
    p();root_measure(bank_a,subvec(bank_c,0,10),false);p();
    add_scaled(row.even[0],bank_b,1);add_scaled(row.odd[0],bank_c,1);
    transposed_norm_phase(position);
    add_scaled(row.odd[0],bank_c,1);add_scaled(row.even[0],bank_b,1);
    p();root_measure(bank_a,subvec(bank_c,0,10),true);p();
}
