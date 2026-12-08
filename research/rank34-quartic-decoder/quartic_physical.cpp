
// SPDX-License-Identifier: Apache-2.0
// Research arithmetic only. Raw input transform and rank-294 GF(4096^4) shear.
// Uses the published rank-42 GF(4096) product tensor.
#include "gates.hpp"
using Poly=vector<int>;
void trim(Poly&p){while(!p.empty()&&!p.back())p.pop_back();}
Poly conv(const Poly&a,const Poly&b){if(a.empty()||b.empty())return {};Poly r(a.size()+b.size()-1);for(unsigned i=0;i<a.size();i++)for(unsigned j=0;j<b.size();j++)r[i+j]^=mul(a[i],b[j]);trim(r);return r;}
void axpy(Poly&a,const Poly&b,int c,int k=0){a.resize(max(a.size(),b.size()+k));for(unsigned j=0;j<b.size();j++)a[j+k]^=mul(b[j],c);trim(a);}
Poly rem(Poly a,const Poly&q){while(a.size()>=q.size()){int k=a.size()-q.size(),f=mul(a.back(),pw(q.back(),4094));axpy(a,q,f,k);}return a;}
int peval(const Poly&a,int v){int z=0;for(auto it=a.rbegin();it!=a.rend();it++)z=mul(z,v)^*it;return z;}
int coeff(const Poly&p,int i){return i>=0&&i<(int)p.size()?p[i]:0;}
void add_scalar(const Vec&a,const Vec&b,int k){
 if(!k)return;
 for(int i=0;i<12;i++){int im=mul(k,1<<i);for(int j=0;j<12;j++)if((im>>j)&1)cx(a[i],b[j]);}
}
void scale_word(const Vec&w,int k){
 assert(k);array<int,12>r{};for(int j=0;j<12;j++){int m=mul(k,1<<j);for(int i=0;i<12;i++)if((m>>i)&1)r[i]|=1<<j;}
 vector<pair<int,int>> ops;auto add=[&](int i,int j){r[j]^=r[i];ops.emplace_back(i,j);};
 for(int i=0;i<12;i++){
  int j=i;while(j<12&&!(r[j]>>i&1))j++;assert(j<12);
  if(i!=j){add(i,j);add(j,i);add(i,j);}
  for(j=0;j<12;j++)if(j!=i&&(r[j]>>i&1))add(i,j);
 }
 for(auto it=ops.rbegin();it!=ops.rend();++it)cx(w[it->first],w[it->second]);
}
Vec words(int slot){return range(12*slot,12);}
void raw_transform(const vector<Poly>&qs){
 Poly U{1};for(auto&q:qs)U=conv(U,q);assert(U.size()==69);
 // Map raw S to 17 residue blocks, then f1,f2.
 vector<Poly> m(70,Poly(70));
 for(int k=0;k<70;k++){
  Poly g(68);for(int j=0;j<68;j++)g[j]=coeff(U,j+k+1);trim(g);
  for(int i=0;i<17;i++){Poly r=rem(g,qs[i]);for(int j=0;j<4;j++)m[4*i+j][k]=coeff(r,j);}
  m[68][k]=coeff(U,k);m[69][k]=coeff(U,k-1);
 }
 // Row reduction to identity; emitted inverse row operations are the desired
 // bijective linear map. All gates are Clifford CX, no work lines.
 size_t begin=tape.size();
 auto add=[&](int a,int b,int c){if(!c)return;for(int i=0;i<70;i++)m[b][i]^=mul(m[a][i],c);add_scalar(words(a),words(b),c);};
 for(int i=0;i<70;i++){
  int k=i;while(k<70&&!m[k][i])k++;assert(k<70);
  if(k!=i){add(i,k,1);add(k,i,1);add(i,k,1);}
  int c=pw(m[i][i],4094);for(int&v:m[i])v=mul(v,c);scale_word(words(i),c);
  for(k=0;k<70;k++)if(k!=i&&m[k][i])add(i,k,m[k][i]);
 }
 for(int i=0;i<70;i++)for(int j=0;j<70;j++)assert(m[i][j]==(i==j));
 // All emitted gates are self inverse; reversing the full reduction gives M.
 reverse(tape.begin()+begin,tape.end());
}
void product48(const Vec& a,const Vec& b,const Vec& out,const Poly&q){
 assert(a.size()==48&&b.size()==48&&out.size()==48);
 vector<Poly> lb;Poly last(7);last[6]=1;
 for(int i=0;i<6;i++){
  Poly p{1};int den=1;
  for(int j=0;j<6;j++)if(i!=j){p=conv(p,Poly{j,1});den=mul(den,i^j);}
  for(auto&v:p)v=mul(v,pw(den,4094));
  assert(peval(p,i)==1);axpy(last,p,pw(i,6));lb.push_back(rem(p,q));
 }
 lb.push_back(rem(last,q));
 for(int i=0;i<7;i++)for(const auto&t:product_terms){
  Vec xw,yw,dw;
  for(int j=0;j<48;j++){
   int v=i==6?(j/12==3?1<<(j%12):0):mul(pw(i,j/12),1<<(j%12));
   if(popcount(unsigned(t[0]&v))&1)xw.push_back(a[j]);
   if(popcount(unsigned(t[1]&v))&1)yw.push_back(b[j]);
   if((mul(t[2],coeff(lb[i],j/12))>>(j%12))&1)dw.push_back(out[j]);
  }
  if(xw.empty()||yw.empty()||dw.empty())continue;
  size_t lo=tape.size();for(unsigned j=1;j<xw.size();j++)cx(xw[j],xw[0]);for(unsigned j=1;j<yw.size();j++)cx(yw[j],yw[0]);
  size_t hi=tape.size();multiout({xw[0],yw[0]},dw);undo(lo,hi);
 }
}
int main(int argc,char**argv){
 if(argc!=5)return 2;ifstream f(argv[1]);vector<Poly> qs(17,Poly(5));for(auto&q:qs)for(auto&v:q)if(!(f>>v))return 3;
 raw_transform(qs);write_kmb(tape,argv[2]);reverse(tape.begin(),tape.end());write_kmb(tape,argv[3]);tape.clear();
 // Product on three disjoint dirty registers, preserve every other input bit.
 product48(range(0,48),range(48,48),range(96,48),qs.back());write_kmb(tape,argv[4]);
}
