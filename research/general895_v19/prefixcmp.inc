// ON*(v<lim): a shared low-to-high prefix circuit instead of disjoint DNF.
// f_i = (!v_i)*f_(i-1) for lim_i=0; !v_i XOR v_i*f_(i-1) for lim_i=1.
// The lowest set bit is an affine NOT. Each subsequent bit costs one CCX.
int cmpcost(int lim){return lim<=0||lim>=64?0:6-__builtin_ctz((unsigned)lim);}
int cmp_open(Full&t,int lim,int scratch){assert(lim>0&&lim<64);int low=__builtin_ctz((unsigned)lim);t.x(scratch);t.cx(VB+low,scratch);for(int i=low+1;i<6;i++){int p=scratch+i-low-1,q=p+1;if(lim>>i&1){t.x(q);t.cx(VB+i,q);t.ccx(VB+i,p,q);}else{t.x(VB+i);t.ccx(VB+i,p,q);t.x(VB+i);}}return scratch+5-low;}
void cmp_close(Full&t,int lim,int scratch){int low=__builtin_ctz((unsigned)lim);for(int i=5;i>low;i--){int p=scratch+i-low-1,q=p+1;if(lim>>i&1){t.x(q);t.cx(VB+i,q);t.erase(VB+i,p,q);}else{t.x(VB+i);t.erase(VB+i,p,q);t.x(VB+i);}}t.cx(VB+low,scratch);t.x(scratch);}
void ltflag(Full&t,int lim,int flag,int scratch=888){if(lim<=0)return;if(lim>=64){t.cx(ON,flag);return;}int p=cmp_open(t,lim,scratch);t.ccx(ON,p,flag);cmp_close(t,lim,scratch);}
