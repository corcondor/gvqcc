// SPDX-License-Identifier: Apache-2.0
// Research CPU reference: one projective Padé state, one shared Laurent-residue
// contraction. No support enumeration, no Forney derivative inversion, no
// weight-34/35 solver selection. NOT a reversible KMB implementation.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
#include <chrono>
using W=uint16_t;
using Poly=std::vector<W>;
using U=uint64_t;
struct GF {
 std::array<W,8190> exp{};std::array<int,4096> log{};
 std::array<W,4096> dual{};
 mutable U muls=0,invs=0;
 GF(){
  int x=1;
  for(int i=0;i<4095;i++){exp[i]=exp[i+4095]=x;log[x]=i;x<<=1;if(x&4096)x^=0x1053;}
  if(x!=1)throw std::runtime_error("field");
  for(int a=0;a<4096;a++){
   W v=0;for(int j=0;j<12;j++)v|=trace(mul(a,1<<j))<<j;
   dual[v]=a;
  }
 }
 W mul(W a,W b)const{++muls;return a&&b?exp[log[a]+log[b]]:0;}
 W inv(W a)const{if(!a)throw std::runtime_error("zero inverse");++invs;return exp[4095-log[a]];}
 W trace(W a)const{W r=a;for(int i=1;i<12;i++){a=mul(a,a);r^=a;}if(r>1)throw std::runtime_error("trace");return r;}
 W pow(W a,int n)const{if(!n)return 1;if(!a)return 0;return exp[((log[a]*n)%4095+4095)%4095];}
} g;
void trim(Poly& a){while(!a.empty()&&!a.back())a.pop_back();}
void axpy(Poly& a,Poly const&b,W scale,int shift){
 if(!scale)return;
 a.resize(std::max(a.size(),b.size()+shift),0);
 for(int j=0;j<int(b.size());j++)a[j+shift]^=g.mul(scale,b[j]);trim(a);
}
void scale(Poly& a,W s){for(auto&x:a)x=g.mul(x,s);trim(a);}
Poly multiply(const Poly&a,const Poly&b){
 if(a.empty()||b.empty())return {};
 Poly r(a.size()+b.size()-1);
 for(int i=0;i<int(a.size());i++)for(int j=0;j<int(b.size());j++)r[i+j]^=g.mul(a[i],b[j]);trim(r);return r;
}
W evaluate(const Poly&a,W x){W y=0;for(auto i=a.rbegin();i!=a.rend();++i)y=g.mul(y,x)^*i;return y;}
struct State{Poly D,V;int eliminations=0,swaps=0;};
// Extended Euclid with simultaneous fraction-free transformations.
// r_i = c_i S mod T^70. Both live rows receive exactly the same projective
// scaling; only one inverse at the end. V is carried, never synthesized
// again from the locator. All raw weights use the same loop.
State decode(const Poly&S){
 if(S.size()!=70)throw std::runtime_error("raw width");
 Poly r0(71),r1=S,c0,c1{1};r0[70]=1;trim(r1);
 if(r1.empty())return {{1},{},0,0};
 int steps=0,swaps=0;
 while(r1.size()>35){
  if(r0.size()<r1.size())throw std::runtime_error("degree invariant");
  while(!r0.empty()&&r0.size()>=r1.size()){
   W a=r1.back(),b=r0.back();int k=int(r0.size()-r1.size());
   scale(r0,a);scale(c0,a);axpy(r0,r1,b,k);axpy(c0,c1,b,k);++steps;
  }
  std::swap(r0,r1);std::swap(c0,c1);++swaps;
  if(r1.empty())throw std::runtime_error("zero rational remainder");
 }
 if(c1.empty()||!c1[0]||c1.size()>36)throw std::runtime_error("Padé degree");
 W unit=g.inv(c1[0]);scale(c1,unit);scale(r1,unit);
 int d=int(c1.size())-1;
 if(int(r1.size())>d)throw std::runtime_error("not proper");
 Poly D(c1.rbegin(),c1.rend()),V(d);
 for(int j=0;j<int(r1.size());j++)V[d-1-j]=r1[j];trim(V);
 return {D,V,steps,swaps};
}
// Public inverse DFT on the multiplicative group. Mixed radix, fixed group
// factors; no secret-dependent lookup or routing. All public arithmetic is
// separately counted from variable-variable products.
Poly fft(const Poly&a,W omega,int dep=0){
 int n=a.size();if(n==1)return a;
 constexpr int factors[]={13,7,5,3,3};
 int r=factors[dep],m=n/r;if(r*m!=n)throw std::runtime_error("radix");
 std::vector<Poly> child(r);
 for(int k=0;k<r;k++){
  Poly b(m);for(int j=0;j<m;j++)b[j]=a[r*j+k];
  child[k]=fft(b,g.pow(omega,r),dep+1);
 }
 Poly out(n);
 for(int j=0;j<n;j++){W w=g.pow(omega,j),v=1,z=0;
  for(int k=0;k<r;k++){z^=g.mul(v,child[k][j%m]);v=g.mul(v,w);}out[j]=z;}
 return out;
}
Poly mask_polynomial(const Poly&mask){
 if(mask.size()!=4095)throw std::runtime_error("mask width");
 Poly t(4095);
 for(int i=0;i<4095;i++)t[i]=g.mul(g.dual[mask[i]],g.exp[4095-i]);
 return fft(t,g.exp[4094]);
}
// A fixed linear evaluation/interpolation basis for block polynomial
// products. Each dynamic product is one pointwise multiplication; the
// linear maps are counted separately. This is a *CPU* implementation, not a
// claim that all simultaneous registers fit in 889 qubits.
struct Basis{
 int n,d;std::vector<Poly> ev,iv;
 U variable_products=0,linear_products=0;
 Basis(int degree):n(2*degree-1),d(degree),ev(n,Poly(n)),iv(n,Poly(n)){
  std::vector<Poly> a(n,Poly(2*n));
  for(int j=0;j<n;j++){
   W x=j,p=1;
   for(int k=0;k<n;k++){ev[j][k]=a[j][k]=p;p=g.mul(p,x);}
   a[j][n+j]=1;
  }
  for(int k=0;k<n;k++){
   int p=k;while(p<n&&!a[p][k])++p;if(p==n)throw std::runtime_error("Vandermonde");
   std::swap(a[p],a[k]);W u=g.inv(a[k][k]);
   for(int j=k;j<2*n;j++)a[k][j]=g.mul(a[k][j],u);
   for(int i=0;i<n;i++)if(i!=k&&a[i][k]){
    W v=a[i][k];for(int j=k;j<2*n;j++)a[i][j]^=g.mul(v,a[k][j]);
   }
  }
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)iv[i][j]=a[i][n+j];
 }
 Poly evaluation(const Poly&x){
  if(int(x.size())>n)throw std::runtime_error("evaluation degree");
  Poly y(n);
  for(int i=0;i<n;i++)for(int j=0;j<int(x.size());j++)if(ev[i][j]){
   y[i]^=g.mul(ev[i][j],x[j]);++linear_products;}
  return y;
 }
 Poly interpolation(const Poly&x,int count){
  Poly y(count);
  for(int i=0;i<count;i++)for(int j=0;j<n;j++)if(iv[i][j]){
   y[i]^=g.mul(iv[i][j],x[j]);++linear_products;}
  return y;
 }
 Poly product_precomputed(const Poly&x,const Poly&ey,int count){
  auto y=evaluation(x);for(int j=0;j<n;j++){y[j]=g.mul(y[j],ey[j]);++variable_products;}
  return interpolation(y,count);
 }
};
struct SharedReducer{
 int d;Basis&b;Poly D,invrev,ed,ei;
 U inverse_series_products=0,blocks=0;
 SharedReducer(const Poly&p,Basis&basis):d(int(p.size())-1),b(basis),D(p),invrev(d){
  if(D.back()!=1)throw std::runtime_error("monic");
  invrev[0]=1;
  for(int i=1;i<d;i++)for(int k=1;k<=i;k++){
   invrev[i]^=g.mul(D[d-k],invrev[i-k]);++inverse_series_products;
  }
  Poly low(D.begin(),D.end()-1);
  ed=b.evaluation(low);ei=b.evaluation(invrev);
 }
 // Given H=low+X^d high, cancel its high bank with a single quotient.
 // The same evaluated denominator and reciprocal are reused in every block,
 // for the entire mask reduction and terminal covector.
 Poly reduce_pair(Poly low,Poly high){
  low.resize(d);high.resize(d);std::reverse(high.begin(),high.end());
  auto qr=b.product_precomputed(high,ei,d);std::reverse(qr.begin(),qr.end());
  auto correction=b.product_precomputed(qr,ed,d);
  for(int j=0;j<d;j++)low[j]^=correction[j];++blocks;return low;
 }
 Poly reduce(const Poly&x){
  Poly r(d);int k=(int(x.size())+d-1)/d;
  for(int i=k-1;i>=0;i--){
   Poly block(d);
   for(int j=0;j<d&&i*d+j<int(x.size());j++)block[j]=x[i*d+j];
   if(i==k-1)r=block;else r=reduce_pair(block,r);
  }
  return r;
 }
 W pairing(const Poly&V,const Poly&T){
  Poly r=reduce(T);
  // Transpose the final remainder/interpolation into one covector.
  // ell(X^k)=[X^(d-1)] (X^k mod D), hence ell(X^(d-1+j))
  // is the j-th coefficient of the already shared reciprocal.
  // Apply this covector to the two live evaluation banks; no separate
  // product polynomial, final quotient, or Forney inverse is generated.
  Poly ell(b.n);
  for(int j=0;j<b.n;j++)for(int k=d-1;k<b.n;k++){
   if(b.iv[k][j]){ell[j]^=g.mul(b.iv[k][j],invrev[k-d+1]);++b.linear_products;}
  }
  auto y=b.evaluation(V),z=b.evaluation(r);
  W value=0;
  for(int j=0;j<b.n;j++){
   W p=g.mul(y[j],z[j]);value^=g.mul(p,ell[j]);b.variable_products+=2;
  }
  return g.trace(value);
 }
};
Poly naive_reduce(Poly p,const Poly&D){
 int d=int(D.size())-1;
 for(int i=int(p.size())-1;i>=d;i--){W v=p[i];for(int j=0;j<d;j++)p[i-d+j]^=g.mul(v,D[j]);}
 p.resize(d);return p;
}
int main(int argc,char**argv){
 int per=argc>1?std::stoi(argv[1]):4;std::mt19937 rng(20261211);
 std::array<U,36> counts{},errors{};
 std::vector<Basis*> bases(36);
 U decode_muls=0,decode_invs=0,block_products=0,linear_products=0,series_products=0,naive_products=0;
 U ratio_fail=0,phase_fail=0,trace_fail=0,locator_fail=0,cases=0,known=0;
 U max_block=0,swaps=0,eliminations=0;
 auto run=[&](const Poly&S,const Poly&mask,int w,int truth,const Poly*loc){
  U m0=g.muls,i0=g.invs;auto state=decode(S);decode_muls+=g.muls-m0;decode_invs+=g.invs-i0;
  int d=int(state.D.size())-1;swaps+=state.swaps;eliminations+=state.eliminations;
  bool err=false;if(d!=w||(loc&&state.D!=*loc)){++locator_fail;err=true;}
  // Verify the raw rational state against every supplied syndrome.
  if(d){
   Poly C(state.D.rbegin(),state.D.rend()),N(d);
   for(int j=0;j<int(state.V.size());j++)N[d-1-j]=state.V[j];
   for(int k=0;k<70;k++){
    W v=0;for(int j=0;j<=d&&j<=k;j++)v^=g.mul(C[j],S[k-j]);
    if(v!=(k<d?N[k]:0)){++ratio_fail;err=true;break;}
   }
  }
  int phase=0;
  if(d){
   auto T=mask_polynomial(mask);
   if(!bases[d])bases[d]=new Basis(d);
   auto&b=*bases[d];U p0=b.variable_products,l0=b.linear_products;
   SharedReducer red(state.D,b);
   phase=red.pairing(state.V,T);
   U p=b.variable_products-p0+red.inverse_series_products;
   block_products+=p;series_products+=red.inverse_series_products;linear_products+=b.linear_products-l0;
   max_block=std::max(max_block,p);
   // Independently evaluate original Q*S identity, using the original
   // raw moments. This is a reference only, never a second production path.
   U n0=g.muls;
   auto r=naive_reduce(T,state.D);W v=0;
   for(int j=0;j<d;j++)v^=g.mul(r[j],S[j]);
   int ref=g.trace(v);naive_products+=g.muls-n0;
   if(ref!=phase){++trace_fail;err=true;}
  }
  if(phase!=truth){++phase_fail;err=true;}
  ++counts[w];errors[w]+=err;++cases;
 };
 for(int w=0;w<=35;w++)for(int k=0;k<per;k++){
  std::vector<int> positions(4095);for(int i=0;i<4095;i++)positions[i]=i;
  std::shuffle(positions.begin(),positions.end(),rng);
  Poly S(70),mask(4095),D{1};int truth=0;
  for(auto&x:mask)x=rng()&4095;
  for(int i=0;i<w;i++){
   int pos=positions[i];W x=g.exp[pos],a=1+rng()%4095,v=a;
   // Force first-moment cancellation on some legal multi-position samples.
   if(k==0&&w>=2&&i==w-1&&S[0]){a=g.mul(S[0],g.inv(x));v=a;}
   for(int j=0;j<70;j++){v=g.mul(v,x);S[j]^=v;}
   D=multiply(D,{x,1});truth^=__builtin_parity(unsigned(a&mask[pos]));
  }
  run(S,mask,w,truth,&D);
 }
 // Optional actual saved counterexample(s): position/amplitude lists supplied
 // only by the test harness. Decoder receives only the generated S and mask.
 if(argc>2){
  std::ifstream f(argv[2]);int w;
  while(f>>w){
   Poly S(70),D{1},mask(4095);
   for(auto&x:mask){unsigned b;if(!(f>>b)||b>4095)throw std::runtime_error("saved mask");x=W(b);}int truth=0;
   for(int i=0;i<w;i++){int pos,a;if(!(f>>pos>>a)||pos<0||pos>=4095||a<=0||a>=4096)throw std::runtime_error("saved support");W x=g.exp[pos],v=a;
    for(int j=0;j<70;j++){v=g.mul(v,x);S[j]^=v;}
    D=multiply(D,{x,1});truth^=__builtin_parity(unsigned(a&mask[pos]));
   }
   run(S,mask,w,truth,&D);++known;
  }
 }
 std::cout<<"{\"scope\":\"CPU reference only; raw S and arbitrary mask; no KMB or official verification\","
 <<"\"cases\":"<<cases<<",\"saved_support_cases\":"<<known<<",\"locator_failures\":"<<locator_fail<<",\"raw_rational_failures\":"<<ratio_fail
 <<",\"phase_failures\":"<<phase_fail<<",\"independent_pairing_failures\":"<<trace_fail
 <<",\"decode_multiplications\":"<<decode_muls<<",\"decode_inversions\":"<<decode_invs
 <<",\"joint_contraction_variable_products\":"<<block_products<<",\"shared_inverse_series_products\":"<<series_products
 <<",\"linear_transform_products\":"<<linear_products<<",\"reference_naive_remainder_products\":"<<naive_products
 <<",\"max_joint_products\":"<<max_block<<",\"eliminations\":"<<eliminations<<",\"swaps\":"<<swaps<<",\"weights\":[";
 for(int w=0;w<=35;w++){if(w)std::cout<<",";std::cout<<"["<<w<<","<<counts[w]<<","<<errors[w]<<"]";}
 std::cout<<"]}\n";
 for(auto*p:bases)delete p;
 return (ratio_fail||phase_fail||trace_fail||locator_fail)?1:0;
}
