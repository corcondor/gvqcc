// SPDX-License-Identifier: Apache-2.0
// Reversible rank-one test W_i=c*V_i, c an order-117 root, on 35 consecutive moments.
#include <bits/stdc++.h>
using namespace std;
using U=uint32_t;using L=uint64_t;
struct Gate{uint8_t op;U a=0,b=0,t=0,condition=0;};
using Tape=vector<Gate>;
#include "kmb_writer.hpp"
#include "rank42.hpp"
using Vec=vector<int>;
Tape tape;
void x(int a){tape.push_back({17,U(a)});}
void cx(int a,int b){assert(a!=b);tape.push_back({33,U(a),U(b)});}
void cc(int a,int b,int d){assert(a!=b&&b!=d&&a!=d);tape.push_back({49,U(a),U(b),U(d)});}
void cswap(int a,int b,int d){assert(a!=b&&b!=d&&a!=d);tape.push_back({50,U(a),U(b),U(d)});}
void undo(size_t first,size_t end){for(size_t i=end;i>first;){Gate g=tape[--i];tape.push_back(g);}}
Vec range(int a,int n){Vec v(n);iota(v.begin(),v.end(),a);return v;}
Vec select_bits(int code,const Vec &bits){Vec s;for(int i=0;i<int(bits.size());++i)if((code>>i)&1)s.push_back(bits[i]);return s;}
void mcx(const Vec &c,int t,const Vec &borrow,bool clean=false){
 int n=int(c.size());if(!n){x(t);return;}if(n==1){cx(c[0],t);return;}if(n==2){cc(c[0],c[1],t);return;}
 assert(int(borrow.size())>=n-2);
 auto ladder=[&](bool bottom){
  if(bottom)cc(c[0],c[1],borrow[0]);
  for(int j=1;j<n-2;j++)cc(borrow[j-1],c[j+1],borrow[j]);
 };
 size_t a=tape.size();ladder(true);size_t b=tape.size();cc(borrow[n-3],c[n-1],t);undo(a,b);
 if(!clean){a=tape.size();ladder(false);b=tape.size();cc(borrow[n-3],c[n-1],t);undo(a,b);}
}
void eqword(const Vec& c,int val,int t,const Vec& borrow,bool clean=false){
 size_t lo=tape.size();for(int k=0;k<int(c.size());++k)if(!((val>>k)&1))x(c[k]);size_t hi=tape.size();
 mcx(c,t,borrow,clean);undo(lo,hi);
}
void multiout(const Vec& ctr,const Vec& out,const Vec& tmp={}){
 if(out.empty())return;
 size_t a=tape.size();for(size_t i=1;i<out.size();++i)cx(out[0],out[i]);size_t b=tape.size();
 mcx(ctr,out[0],tmp,true);undo(a,b);
}
int mul(int a,int b){
 int c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&4096)a^=0x1053;}return c;
}
int pw(int x,int e){int y=1;for(;e;e>>=1,x=mul(x,x))if(e&1)y=mul(y,x);return y;}
Vec basis_image(int exponent){Vec v;for(int i=0;i<12;i++)v.push_back(pw(1<<i,exponent));return v;}
int project(int mask,const Vec& map){int r=0;for(int j=0;j<int(map.size());++j)r|=(popcount(unsigned(mask&map[j]))&1)<<j;return r;}
void bilinear(const Vec& left,const Vec& leftmap,const Vec& right,const Vec& rightmap,const Vec& dst){
 for(auto &p:product_terms){
  Vec a=select_bits(project(p[0],leftmap),left),b=select_bits(project(p[1],rightmap),right),d=select_bits(p[2],dst);
  if(a.empty()||b.empty()||d.empty())continue;
  size_t lo=tape.size();for(size_t j=1;j<a.size();j++)cx(a[j],a[0]);for(size_t j=1;j<b.size();j++)cx(b[j],b[0]);
  size_t hi=tape.size();multiout({a[0],b[0]},d);undo(lo,hi);
 }
}
template<class F> void anf(const Vec& input,const Vec& output,const Vec& tmp,int max_degree,F function){
 int n=input.size();Vec coeff(1<<n);
 for(int i=0;i<1<<n;i++)coeff[i]=function(i);
 for(int bit=0;bit<n;bit++)for(int i=0;i<1<<n;i++)if(i&(1<<bit))coeff[i]^=coeff[i^(1<<bit)];
 for(int i=0;i<1<<n;i++)if(coeff[i]){assert(popcount(unsigned(i))<=max_degree);multiout(select_bits(i,input),select_bits(coeff[i],output),tmp);}
}
