// SPDX-License-Identifier: Apache-2.0
// Exact factor-residual seam admission, conservative path-local symbolic values.
#define main rank_original_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <bitset>
struct Site{u64 lo,cut,hi;vector<u32> W,C;vector<F> base;set<u32> coins;vector<u64> scope;bool legal=true;};
int main(int ac,char**av){
 assert(ac==2);Kmb k;k.load(av[1]);assert(k.nq==900&&k.nops==132046043);
 vector<Site> sites={
 {117278019,117282297,117282547,{5,15,30,44,48,67,98,103,121,123,131,146,156,162,163,190,210,255,261,276,307,328,379,837},{63,112,115,179,189,243}},
 {123187327,123191580,123191830,{1,9,26,30,54,72,81,85,97,146,151,162,179,188,189,219,232,243,277,280,287,347,359,379},{44,78,131,163,168,328}}
 };
 Algebra A(96);vector<F> q(k.nq),b(k.nb);vector<vector<F>> stack;vector<u64> scopes;
 vector<bool> publicbit(k.nb);
 for(auto&[name,ids]:k.regs)for(auto j:ids){j&=0x7fffffff;if(name[0]=='S')q[j]=A.fresh();else if(name[0]=='E'){b[j]=A.fresh();publicbit[j]=true;}}
 auto guard=[&](u32 c){return c>>31?A.add(b[c&0x7fffffff],one):b[c&0x7fffffff];};
 KDec d(k);KOp o;
 while(d.next(o)){
  u64 i=d.i-1;int op=o.base;u32 a=o.q[0],z=o.q[1],t=o.q[2];
  bool wr=op==OP_HMR||op==OP_BS0||op==OP_BS1||op==OP_BINV;
  for(auto&s:sites){
   if(i==s.lo){s.base=q;s.scope=scopes;cout<<"FACTOR_START "<<s.lo<<" scope "<<s.scope.size()<<"\n";}
   if(i>=s.lo&&i<s.cut){
    if(o.hascond||op==OP_POP)s.legal=false;
    switch(op){case OP_X:s.base[a]=A.add(s.base[a],one);break;case OP_CX:s.base[z]=A.add(s.base[z],s.base[a]);break;case OP_SWAP:swap(s.base[a],s.base[z]);break;case OP_CCX:break;default:s.legal=false;break;}
   }
   if(i==s.cut){
    int known=0,zero_count=0,clean=0;vector<F> nonzero;
    for(u32 w:s.W){known+=s.base[w].empty()||s.base[w]==one;zero_count+=s.base[w].empty();nonzero.push_back(s.base[w]);}
    for(u32 w:s.C)clean+=q[w].empty()&&s.base[w].empty();
    cout<<"FACTOR_OFFSET "<<s.lo<<" zeros "<<zero_count<<" constants "<<known<<" offset_rank "<<basis(nonzero).size()<<" clean "<<clean<<" same_scope "<<(s.scope==scopes)<<"\n";
    if(zero_count!=24||clean!=6||s.scope!=scopes)s.legal=false;
   }
   if(i>=s.cut&&i<s.hi&&wr){s.coins.insert(o.bit);if(publicbit[o.bit])s.legal=false;}
   if(i>=s.hi&&!s.coins.empty()){
    if(o.hascond&&s.coins.count(o.cond&0x7fffffff)){s.legal=false;cout<<"COIN_LIVE "<<s.lo<<" "<<i<<"\n";s.coins.erase(o.cond&0x7fffffff);}
    if(wr&&s.coins.count(o.bit)){
     if(op==OP_BINV){s.legal=false;s.coins.erase(o.bit);}
     else if(!o.hascond&&scopes.size()<=s.scope.size()&&equal(scopes.begin(),scopes.end(),s.scope.begin()))s.coins.erase(o.bit);
    }
   }
  }
  if(op==OP_POP){
   if(o.hascond){stack.push_back(q);scopes.push_back(i);}
   else{assert(!stack.empty());for(u32 j=0;j<900;j++)if(q[j]!=stack.back()[j])q[j]=A.fresh();stack.pop_back();scopes.pop_back();}
   continue;
  }
  F g=o.hascond?guard(o.cond):one;if(g.empty())continue;
  switch(op){
   case OP_X:q[a]=A.add(q[a],g);break;
   case OP_CX:q[z]=A.add(q[z],A.prod(g,q[a]));break;
   case OP_CCX:q[t]=A.add(q[t],A.prod(g,A.prod(q[a],q[z])));break;
   case OP_SWAP:{F p=q[a];q[a]=A.sel(g,q[a],q[z]);q[z]=A.sel(g,q[z],p);break;}
   case OP_CSWAP:{F p=A.prod(A.prod(g,q[a]),A.add(q[z],q[t]));q[z]=A.add(q[z],p);q[t]=A.add(q[t],p);break;}
   case OP_HMR:case OP_R:q[a]=A.sel(g,q[a],zero);break;
   default:break;
  }
  if(wr)b[o.bit]=A.fresh();
 }
 assert(stack.empty());
 for(auto&s:sites)cout<<(s.legal?"FACTOR_SAFE ":"FACTOR_REJECT ")<<s.lo<<" remaining_private "<<s.coins.size()<<"\n";
}
