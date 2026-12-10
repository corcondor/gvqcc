// SPDX-License-Identifier: Apache-2.0
// Research-only: raw S1..S70 -> exact norm multiplicity digit phase.
// Upstream raw fraction conversion: corcondor/gvqcc e18fe95c (Syed Asad Ali lineage).
#define DQI_RESIDUE_HMR_LIBRARY
#include "residue_hmr.cpp"
#undef DQI_RESIDUE_HMR_LIBRARY
namespace {
const Vec countwire=range(876,6), carry=range(882,5);
void reset_and(int a,int b,int t) {hmr(t,debt);conditioned_cz(a,b,debt);}
void increment(bool dec) {
 if(dec) for(int q:countwire)x(q);
 cc(is_root,countwire[0],carry[0]);
 for(int i=1;i<5;i++) cc(carry[i-1],countwire[i],carry[i]);
 for(int i=5;i>=1;i--) {
  cx(carry[i-1],countwire[i]);
  reset_and(i==1?is_root:carry[i-2],countwire[i-1],carry[i-1]);
 }
 cx(is_root,countwire[0]);
 if(dec)for(int q:countwire)x(q);
}
void point(const Row& row,int j,bool dec){
 const int root=pw(2,j);
 x(bank_a[0]);add_scaled(row.odd[0],bank_a,root);
 for(int q:bank_a)x(q);
 const Vec w=range(864,10);
 build_prefix(bank_a,w);cc(w.back(),bank_a.back(),is_root);
 increment(dec);
 reset_and(w.back(),bank_a.back(),is_root);erase_prefix(bank_a,w);
 for(int q:bank_a)x(q);
 add_scaled(row.odd[0],bank_a,root);x(bank_a[0]);
}
void foldscan(Plane& plane,const Row& row,int size,int offset,int words,bool dec){
 if(size==1){point(row,offset,dec);plane.write_tape();return;}
 const int child=size==65?13:1;
 const int step=4095/size;
 for(int k=0;k<size/child;k++){
  int next=offset+k*step,c=pw(2,child*next%4095);
  for(int j=child;j<words;j++)add_scaled(row.odd[j],row.odd[j%child],pw(c,j/child));
  Tape fold;fold.swap(tape);
  for(auto& g:fold)plane.gate(g);
  foldscan(plane,row,child,next,min(words,child),dec);
  for(auto i=fold.rbegin();i!=fold.rend();++i)plane.gate(*i);
 }
}
void phaseclasses(Plane& p,const Row& row,int first,int last){
 for(int j=first;j<last;j++){
  foldscan(p,row,65,j,35,false);
  // Public test query: mask bits 6*j+b are NOT original DQI mask semantics.
  for(int b=0;b<6;b++)z_if(countwire[b],6*j+b);
  p.write_tape();
  foldscan(p,row,65,j,35,true);
 }
}
}
int main(int argc,char** argv)try{
 if(argc!=4)throw runtime_error("usage: normraw PLANE firstclass endclass");
 int n=stoi(argv[1]),a=stoi(argv[2]),b=stoi(argv[3]);
 share_rotations_and_norm=true;
 Plane p(n);
 walk(p,[&](Plane& q,const Row& r){phaseclasses(q,r,a,b);});
 for(U bit=mask_bits;bit<bit_count;bit++)p.gate({64,0,0,bit});
 p.flush();
 if(n<=0){cout<<bit_count;for(int i=1;i<=9;i++)cout<<' '<<p.lengths[i];cout<<'\n';}
}catch(const exception& e){cerr<<e.what()<<'\n';return 1;}
