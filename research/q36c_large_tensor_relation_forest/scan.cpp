// SPDX-License-Identifier: Apache-2.0
// Find maximal independent nonlinear layers through affine transport.
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <array>
#include <algorithm>
#include <cassert>
#include <fstream>
#include <iostream>
using namespace std;
int main(int ac,char**av){
 assert(ac==3);Kmb k;k.load(av[1]);assert(k.nq==900&&k.nops==132046043);
 ofstream out(av[2]);assert(out);
 array<array<u64,32>,900> dep{};
 u64 lo=0,first=0,last=0,windows=0,paid=0;int n=0;
 auto flush=[&](u64 i){
  if(n>=129){u64 a=max(lo,first>8192?first-8192:0),b=min(i,last+8193);
   if(b>a&&b-a<=500000){out<<a<<" "<<b<<" "<<n<<"\n";windows++;paid+=n;}
  }
  if(n)for(auto&x:dep)x.fill(0);
  n=0;lo=i;
 };
 KDec d(k);KOp o;
 while(d.next(o)){
  u64 i=d.i-1;int a=o.q[0],b=o.q[1],t=o.q[2];
  if(o.op==OP_CCX){
   bool taint=false;for(int j=0;j<(n+63)/64;j++)taint|=(dep[a][j]|dep[b][j])!=0;
   if(n==2048||taint)flush(i);
   if(!n)first=i;last=i;dep[t][n/64]^=1ULL<<(n%64);n++;
  }else if(o.op==OP_CX){if(n){for(int j=0;j<(n+63)/64;j++)dep[b][j]^=dep[a][j];}}
  else if(o.op==OP_SWAP){if(n)swap(dep[a],dep[b]);}
  else if(o.op!=OP_X){flush(i);lo=i+1;}
 }
 flush(k.nops);
 cout<<"LARGE_WINDOWS "<<windows<<" covered_CCX "<<paid<<"\n";
}
