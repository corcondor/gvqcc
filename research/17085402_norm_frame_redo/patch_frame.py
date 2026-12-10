"""Preserve 17085402 rank-two path, no general decoder substitute."""
from pathlib import Path
p=Path("rank_two_short.cpp")
s=p.read_text()
code=r'''
// Measured norm tower; GF64 rank15, GF8 rank6. All work words clean,
// destination may be dirty; source and destination restored except inverse XOR.
// One classical covector bit and six measurement bits, reused after repayment.
constexpr U frame_coin=table_tmp+1;
constexpr U frame_parity=table_tmp;
static const int r15[15][3]={{25,25,42},{56,56,9},{33,33,35},{23,23,13},{32,32,14},{55,55,3},{29,29,34},{30,30,16},{3,3,50},{19,19,62},{6,6,22},{21,21,40},{28,28,23},{48,48,18},{44,44,5}};
void check_rank15(){
 for(int a=0;a<64;a++)for(int b=0;b<64;b++){int c=0;for(auto &p:r15)if((popcount(unsigned(a&p[0]))&1)&&(popcount(unsigned(b&p[1]))&1))c^=p[2];assert(c==multiplyF(a,b,6));}
}
void take_frame(const Vec& w){for(size_t j=0;j<w.size();j++)tape.push_back({80,U(w[j]),0,frame_coin+U(j)});}
void frame_covector(int v,int n){
 clear_bit(frame_parity);
 for(int j=0;j<n;j++)if(v>>j&1)xor_bit(frame_parity,frame_coin+j);
}
void clear_frame(int n){clear_bit(frame_parity);for(int j=0;j<n;j++)clear_bit(frame_coin+j);}
void repay_controls(const Vec& ctr,int mask,int n){
 if(!mask)return;
 assert(!ctr.empty()&&ctr.size()<=2);
 frame_covector(mask,n);
 if(ctr.size()==1)z_if(ctr[0],frame_parity);
 else tape.push_back({160,U(ctr[0]),U(ctr[1]),0,frame_parity});
}
template<size_t N>void repay_rank(const Vec& a,const Vec& b,int width,const int(&terms)[N][3]){
 for(auto&p:terms){auto l=select_bits(p[0],a),r=select_bits(p[1],b);size_t lo=tape.size();
 for(size_t j=1;j<l.size();j++)cx(l[j],l[0]);for(size_t j=1;j<r.size();j++)cx(r[j],r[0]);size_t hi=tape.size();
 repay_controls({l[0],r[0]},p[2],width);undo(lo,hi);}
}
template<class F>void repay_anf(const Vec& w,int n,F f){
 Vec coeff(1<<w.size());for(int i=0;i<int(coeff.size());i++)coeff[i]=f(i);
 for(int bit=0;bit<int(w.size());bit++)for(int i=0;i<int(coeff.size());i++)if(i&(1<<bit))coeff[i]^=coeff[i^(1<<bit)];
 assert(!coeff[0]);
 for(int i=1;i<int(coeff.size());i++)if(coeff[i])repay_controls(select_bits(i,w),coeff[i],n);
}
void xor_inverse_frame(const Vec& in,const Vec& dest,const Vec& work){
 assert(in.size()==12&&dest.size()==12&&work.size()>=18);
 static const Tower T=tower(12),K=tower(6);
 static const bool checked=(check_rank15(),true);(void)checked;
 auto a=subvec(in,0,6),b=subvec(in,6,6),za=subvec(dest,0,6),zb=subvec(dest,6,6);
 auto n=subvec(work,0,6),m=subvec(work,6,3),j=subvec(work,9,3),iv=subvec(work,12,6);
 auto u=subvec(n,0,3),v=subvec(n,3,3),ia=subvec(iv,0,3),ib=subvec(iv,3,3);
 auto sa=[](int x){return multiplyF(x,x,6);};
 auto sb=[&](int x){return multiplyF(T.delta,sa(x),6);};
 auto su=[](int x){return multiplyF(x,x,3);};
 auto sv=[&](int x){return multiplyF(K.delta,su(x),3);};
 auto inv3=[](int x){return powerF(x,6,3);};
 linear_transform(in,T.to);linear_transform(dest,T.to);
 anf(a,n,{},1,sa);anf(b,n,{},1,sb);smul(a,b,n,r15);
 linear_transform(n,K.to);
 anf(u,m,{},1,su);anf(v,m,{},1,sv);smul(u,v,m,t3);
 anf(m,j,{},2,inv3);
 for(int k=0;k<3;k++)cx(v[k],u[k]);smul(u,j,ia,t3);for(int k=0;k<3;k++)cx(v[k],u[k]);smul(v,j,ib,t3);
 linear_transform(iv,K.from);
 for(int k=0;k<6;k++)cx(b[k],a[k]);smul(a,iv,za,r15);for(int k=0;k<6;k++)cx(b[k],a[k]);smul(b,iv,zb,r15);
 linear_transform(dest,T.from);
 linear_transform(iv,K.to);
 take_frame(ib);repay_rank(v,j,3,t3);clear_frame(3);
 for(int k=0;k<3;k++)cx(v[k],u[k]);take_frame(ia);repay_rank(u,j,3,t3);clear_frame(3);for(int k=0;k<3;k++)cx(v[k],u[k]);
 take_frame(j);repay_anf(m,3,inv3);clear_frame(3);
 take_frame(m);repay_anf(u,3,su);repay_anf(v,3,sv);repay_rank(u,v,3,t3);clear_frame(3);
 linear_transform(n,K.from);
 take_frame(n);repay_anf(a,6,sa);repay_anf(b,6,sb);repay_rank(a,b,6,r15);clear_frame(6);
 linear_transform(in,T.from);
}
void determinant_frame(){
 const size_t a=tape.size();add_product(moment(0),moment(2),address);
 add_linear(moment(1),address,basis_image(2));const size_t b=tape.size();
 xor_inverse_frame(address,det_inverse,range(864,24));
 undo(a,b);
}
'''
anchor="void compute_inverse_determinant() {"
assert s.count(anchor)==1
s=s.replace(anchor,code+"\n"+anchor)
# Only the first and the final inverse are allowed to use both clean locator banks.
# The middle recovery still has locator_sum live; do not borrow it.
old="    const size_t filter_end = tape.size();\n    compute_inverse_determinant();"
assert s.count(old)==1
s=s.replace(old,old.replace("compute_inverse_determinant();","determinant_frame();"))
old="    undo(recover, recovered);"
assert s.count(old)==1
s=s.replace(old,"    determinant_frame();")
# high-tree scratch det_inverse[0..5] has been HMR-cleared before entry.
# Low tree borrows dirty syndrome words off-chart; leave it strictly unitary.
old="        cx(parent, child);\n        cc(parent, address[bit], child);\n    };"
assert s.count(old)==1
s=s.replace(old,"        cx(parent, child);\n        tape.push_back({80,U(child),0,frame_coin});\n        tape.push_back({160,U(parent),U(address[bit]),0,frame_coin});\n        clear_bit(frame_coin);\n    };")
Path("rank_two_frame.cpp").write_text(s)
