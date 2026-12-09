// SPDX-License-Identifier: Apache-2.0
// Shared 198-CCX inverse as in the independently tested D/N residue circuit.
#include "gates.hpp"
#include "tower.hpp"

void swap_words(const Vec& input,int left,int right,const Vec& borrow) {
    int diff=left^right, pivot=countr_zero(unsigned(diff));
    // Conjugate this transposition into a single flip on a 5-bit address.
    int from=left;size_t a=tape.size();
    for(int j=0;j<int(input.size());++j)if(j!=pivot&&(diff>>j&1)){
        cx(input[pivot],input[j]);
        if(left>>pivot&1)from ^= 1<<j;
    }
    Vec controls;
    for(int j=0;j<int(input.size());++j)if(j!=pivot){
        controls.push_back(input[j]);if(!(from>>j&1))x(input[j]);
    }
    size_t b=tape.size();
    mcx(controls,input[pivot],borrow,true);
    undo(a,b);
}
void permute3(const Vec& w,Vec map){
    Vec current={0,1,2,3,4,5,6,7};
    for(int i=0;i<8;i++){
        if(current[i]==map[i])continue;
        int j=int(find(current.begin()+i,current.end(),map[i])-current.begin());
        assert(j<8);
        swap_words(w,current[i],current[j],{});swap(current[i],current[j]);
    }
}
void controlled_scale8(int ctrl,const Vec& word,int factor){
    Vec map(8);for(int i=0;i<8;i++)map[i]=multiplyF(i,factor,3);
    size_t start=tape.size();linear_transform(word,map);
    for(size_t j=start;j<tape.size();j++){
        auto g=tape[j];assert(g.op==33);tape[j]={49,U(ctrl),g.a,g.b};
    }
}
void inplace_inverse64(const Vec& w,const Vec& n){
    static const Tower T=tower(6);
    Vec a=subvec(w,0,3),b=subvec(w,3,3);
    linear_transform(w,T.to);
    auto addnorm=[&](){
        anf(a,n,{},1,[](int x){return multiplyF(x,x,3);});
        anf(b,n,{},1,[&](int x){return multiplyF(T.delta,multiplyF(x,x,3),3);});
        smul(a,b,n,t3);
    };
    addnorm();
    Vec log_inv(8),inv8(8);
    log_inv[0]=7;
    for(int i=0;i<7;i++)log_inv[powerF(2,i,3)]=(7-i)%7;
    for(int i=0;i<8;i++)inv8[i]=powerF(i,6,3);
    size_t start=tape.size();permute3(n,log_inv);size_t encoded=tape.size();
    for(int j=0;j<3;j++)cx(b[j],a[j]); // conjugation
    for(int j=0;j<3;j++){
        int factor=powerF(2,1<<j,3);
        controlled_scale8(n[j],a,factor);controlled_scale8(n[j],b,factor);
    }
    undo(start,encoded);
    permute3(n,inv8); // now equals norm of the transformed element
    addnorm();
    linear_transform(w,T.from);
}
void inverse12(const Vec& input,const Vec& dest,const Vec& work){
    const auto T=tower(12);
    auto A=subvec(input,0,6),B=subvec(input,6,6),za=subvec(dest,0,6),zb=subvec(dest,6,6);
    auto norm=subvec(work,0,6),bor=subvec(work,6,3);
    size_t start=tape.size();
    linear_transform(input,T.to);
    linear_transform(dest,T.to);
    anf(A,norm,{},1,[&](int q){return multiplyF(q,q,6);});
    anf(B,norm,{},1,[&](int q){return multiplyF(T.delta,multiplyF(q,q,6),6);});
    smul(A,B,norm,t6);
    inplace_inverse64(norm,bor);
    size_t ready=tape.size();
    for(int k=0;k<6;k++)cx(B[k],A[k]);
    smul(A,norm,za,t6);
    for(int k=0;k<6;k++)cx(B[k],A[k]);
    smul(B,norm,zb,t6);
    undo(start,ready);
}
