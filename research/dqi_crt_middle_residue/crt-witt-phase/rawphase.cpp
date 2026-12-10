// SPDX-License-Identifier: Apache-2.0
// Raw weighted syndrome -> reciprocal locator -> original-mask phase.
// Upstream Syed Asad Ali lineage, see pinned source/NOTICE.
#define DQI_RESIDUE_HMR_LIBRARY
#include "residue_hmr.cpp"
#undef DQI_RESIDUE_HMR_LIBRARY
#include "joint.hpp"
namespace {
const Vec norm6=range(876,6),invwork=range(882,3),num6=range(840,6);
#include "inverse19.hpp"
int tr6(int a){int t=0;for(int i=0;i<6;i++){t^=a;a=multiplyF(a,a,6);}assert(t==0||t==1);return t;}
void debt6(const Vec& a,const Vec& b){
 for(auto& term:t6){Vec l=select_bits(term[0],a),r=select_bits(term[1],b);clear_bit(joint_tmp);
  for(int i=0;i<6;i++)if(term[2]>>i&1)xor_bit(joint_tmp,debt+i);
  auto at=tape.size();for(size_t i=1;i<l.size();i++)cx(l[i],l[0]);for(size_t i=1;i<r.size();i++)cx(r[i],r[0]);
  auto end=tape.size();conditioned_cz(l[0],r[0],joint_tmp);undo(at,end);
 }
}
void linear_debt6(const Vec& a,int factor){
 for(int i=0;i<6;i++){int c=multiplyF(factor,multiplyF(1<<i,1<<i,6),6);clear_bit(joint_tmp);
  for(int j=0;j<6;j++)if(c>>j&1)xor_bit(joint_tmp,debt+j);z_if(a[i],joint_tmp);}
}
void measure6(const Vec& a){for(int i=0;i<6;i++)hmr(a[i],debt+i);}
void phase_leaf(const Row& row,int exponent){
 const int root=pw(2,exponent),pos=(4095-exponent)%4095;
 const auto locator=[&](){x(bank_a[0]);add_scaled(row.odd[0],bank_a,root);add_scaled(row.odd[1],bank_a,mul(root,root));};
 locator();root_flag(false);locator();
 static const Tower F=tower(12);
 static const auto dual=[](){Vec t(12);for(int x=1;x<4096;x++){int d=trace_dual(x);if((d&(d-1))==0&&d)t[countr_zero(unsigned(d))]=x;}for(int x:t)assert(x);return t;}();
 size_t at=tape.size();
 for(int i=0;i<12;i++)for(int j=0;j<12;j++){int col=F.to[mul(1<<i,dual[j])];for(int k=0;k<12;k++)if(col>>k&1)cx_if(row.even[0][i],bank_b[k],12*pos+j);}
 add_scaled(row.odd[0],bank_c,1);linear_transform(bank_c,F.to);size_t prepared=tape.size();
 Vec a=subvec(bank_c,0,6),b=subvec(bank_c,6,6),c=subvec(bank_b,0,6),d=subvec(bank_b,6,6);
 anf(a,norm6,{},1,[](int v){return multiplyF(v,v,6);});anf(b,norm6,{},1,[&](int v){return multiplyF(F.delta,multiplyF(v,v,6),6);});smul(a,b,norm6,t6);
 const Vec inv6=range(846,6);inverse19_xor(norm6,inv6);
 smul(c,b,num6,t6);smul(d,a,num6,t6);
 for(int i=0;i<6;i++){Vec q;for(int j=0;j<6;j++)if(tr6(multiplyF(1<<i,1<<j,6)))q.push_back(inv6[j]);assert(!q.empty());
  size_t begin=tape.size();for(size_t k=1;k<q.size();k++)cx(q[k],q[0]);size_t end=tape.size();phase(is_root,num6[i],q[0]);undo(begin,end);}
 measure6(num6);debt6(c,b);debt6(d,a);inverse19_xor(norm6,inv6);
 measure6(norm6);debt6(a,b);linear_debt6(a,1);linear_debt6(b,F.delta);undo(at,prepared);
 locator();root_flag(true);locator();
}
void phase_orbit(Plane& plane,const Row& row,int depth,int size,int offset,int nwords,int dwords){
 if(size==1){phase_leaf(row,offset);plane.write_tape();return;}
 constexpr int factors[]{13,7,5,3,3};int child=size/factors[depth];
 for(int k=0;k<factors[depth];k++){int next=offset+k*(4095/size),c=pw(2,child*next%4095),c2=mul(c,c);
  for(int j=child;j<nwords;j++)add_scaled(row.even[j],row.even[j%child],pw(c,j/child));
  for(int j=2*child;j<dwords;j++)add_scaled(row.odd[j],row.odd[j%(2*child)],pw(c2,j/(2*child)));
  Tape fold;fold.swap(tape);for(auto& g:fold)plane.gate(g);phase_orbit(plane,row,depth+1,child,next,min(nwords,child),min(dwords,2*child));
  for(auto i=fold.rbegin();i!=fold.rend();++i)plane.gate(*i);
 }
}
}
int main(int argc,char** argv)try{
 if(argc!=2)throw runtime_error("usage: rawphase PLANE");
 int n=stoi(argv[1]);share_rotations_and_norm=true;wide_block=3;crt_enabled=true;Plane p(n);
 joint_walk(p,[&](Plane& q,const Row& row){phase_orbit(q,row,0,4095,0,35,35);});
 for(U bit=mask_bits;bit<joint_bits;bit++)p.gate({64,0,0,bit});
 p.flush();if(n<=0){cout<<joint_bits;for(int i=1;i<=9;i++)cout<<' '<<p.lengths[i];cout<<'\n';}
}catch(const exception& e){cerr<<e.what()<<'\n';return 1;}
