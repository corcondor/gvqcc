// Zero-clean-scratch middle product from #522's reversible output-pivot idea.
// In this implementation input parities also occupy their own reversible pivots.
void product_zero(Full&t,int a,int b,int dst){
 assert(a!=b&&a!=dst&&b!=dst);
 for(auto v:baseT){
  int u=__builtin_ctz((unsigned)v.l),w=__builtin_ctz((unsigned)v.r),p=__builtin_ctz((unsigned)v.v);
  for(int j=0;j<12;j++){if(j!=u&&(v.l>>j&1))t.cx(a+j,a+u);if(j!=w&&(v.r>>j&1))t.cx(b+j,b+w);if(j!=p&&(v.v>>j&1))t.cx(dst+p,dst+j);}
  t.ccx(a+u,b+w,dst+p);
  for(int j=11;j>=0;j--){if(j!=p&&(v.v>>j&1))t.cx(dst+p,dst+j);if(j!=w&&(v.r>>j&1))t.cx(b+j,b+w);if(j!=u&&(v.l>>j&1))t.cx(a+j,a+u);}
 }
}
void bulkcross_zero(Full&t,const vector<int>&A,const vector<int>&B,const vector<int>&out){
 int n=B.size(),l=A.size(),h=out.size();assert(n==l+h-1);auto &g=lagrange(n);
 for(int j=0;j<n;j++){auto &p=g.powers[j];auto &c=g.lag[j];auto ap=evplan(A,P(p.begin(),p.begin()+l)),bp=evplan(B,c);int av=evalmove(t,ap),bv=evalmove(t,bp);for(int i=1;i<h;i++)accumw(t,out[0],out[i],p[i]);product_zero(t,av,bv,out[0]);for(int i=1;i<h;i++)accumw(t,out[0],out[i],p[i]);evalmove(t,bp,true);evalmove(t,ap,true);}
}
// Controlled NOT using only borrowed arbitrary-state qubits. The four-step echo
// toggles target by the full conjunction and returns all borrowed data unchanged.
int dc[16],ds[16];
void initdc(){dc[0]=dc[1]=0;dc[2]=1;for(int n=3;n<16;n++){dc[n]=1000000;for(int r=2;r<n;r++){int z=2*(dc[r]+dc[n-r+1]);if(z<dc[n]){dc[n]=z;ds[n]=r;}}}}
void dirty_mcx(Full&t,const vector<int>&v,int dst,vector<int>w){
 int n=v.size();if(!n){t.x(dst);return;}if(n==1){t.cx(v[0],dst);return;}if(n==2){t.ccx(v[0],v[1],dst);return;}
 assert(!w.empty());int anc=w.back();w.pop_back();int r=ds[n];vector<int>a(v.begin(),v.begin()+r),b(v.begin()+r,v.end());b.push_back(anc);
 for(int i=0;i<2;i++){dirty_mcx(t,a,anc,w);dirty_mcx(t,b,dst,w);}
}
// f = ON & (v>=lim). Its XOR with ON is ON & (v<lim).
// Extra control Dbit is optional. Negative controls are Clifford conjugations.
int dirty_cost(int lim,bool extra){int c=dc[1+extra];for(int b=5;b>=0;b--)if(lim>>b&1)c+=dc[7-b+extra];return c;}
void dirty_ge(Full&t,int lim,int dst,const vector<int>&w,int extra=-1){
 vector<int> c{ON};if(extra>=0)c.push_back(extra);dirty_mcx(t,c,dst,w);
 for(int b=5;b>=0;b--)if(lim>>b&1){vector<int>v=c,neg;for(int j=b;j<6;j++){v.push_back(VB+j);if(j==b||!(lim>>j&1))neg.push_back(VB+j);}for(int x:neg)t.x(x);dirty_mcx(t,v,dst,w);for(int x:neg)t.x(x);}
}
// Final masked word occupies the last 12 bits, leaving no clean flag slot.
// Eleven data bits use the normal flag. Undo flag with borrowed data; compute
// the final data bit by a dirty-controlled conjunction. After the convolution,
// all 12 bits are HMR'ed, so the ordinary flag scratch is available again.
void last_mask(Full&t,int i,int D,const vector<int>&borrow){int flag=894,tmp=883;t.cx(ON,flag);ltflag(t,i,flag,888);for(int j=0;j<11;j++)t.ccx(D+j,flag,tmp+j);dirty_ge(t,i,flag,borrow);dirty_ge(t,i,flag,borrow,D+11);}
void last_unmask(Full&t,int i,int D){int tmp=883,flag=894;t.hword(tmp);t.cx(ON,flag);ltflag(t,i,flag,888);for(int j=0;j<12;j++)t.op(160,D+j,flag,0,0,C1+j);ltclear(t,i,flag,true,888);t.clearbits();}
long long four_blocks=0;
// Exact flag construction + measurement repayment count, unlike the older
// schedule's upper bound. Used to decide whether fourth-bank dirty routing pays.
int fcost(int i){int r=0;for(int b=5;b>=0;b--)if(i>>b&1)r+=6-b;return r;}
int fclear(int i){return fcost(i)-__builtin_popcount((unsigned)i);}
long long blockprice(int lo,int hi,int q){int l=hi-lo+1,h=q-hi-1;long long c=42LL*(l*(l-1)/2+min(l*h,l+h-1));for(int i=lo;i<=hi;i++){long long z=12+fcost(i)+fclear(i);c+=2*z-12; // ordinary mask and cleanup: 12 paid + twice flag compute/clear
 if(i<hi)c+=z; // internal triangular update: 12 paid + one flag compute/clear
 }
 if(l==4){ // replace the fourth ordinary staging/cleanup cost
  int i=hi; c-=12+2*(fcost(i)+fclear(i));c+=11+2*fcost(i)+fclear(i)+dirty_cost(i,false)+dirty_cost(i,true);
 }
 return c;
}
