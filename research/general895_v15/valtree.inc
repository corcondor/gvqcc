// Width-constrained first-nonzero priority encoder; no fixed-degree promise.
struct VP {int cost=1000000,split=0;};
VP vdp[36][13];
void initval(){for(int s=0;s<=12;s++)vdp[1][s]={1,0};for(int n=2;n<=35;n++)for(int s=1;s<=12;s++)for(int k=1;k<n&&k<=s;k++){
 int c=vdp[k][s].cost+vdp[n-k][s-1].cost+2*k-1;
 if(c<vdp[n][s].cost)vdp[n][s]={c,k};}}
void clear_product(Full&t,const vector<int>&v,int dst,const vector<int>&scratch){t.op(80,dst,0,0,FLAGCOIN);andphase(t,v,scratch,FLAGCOIN);t.op(64,0,0,0,FLAGCOIN);}
void zclear(Full&t,int a,int dst,const vector<int>&scratch){vector<int> v=rangev(a,12);for(int j:v)t.x(j);clear_product(t,v,dst,scratch);for(int j:v)t.x(j);}
void priority_tree(Full&t,int lo,int n,int pre,vector<int> sc){
 if(n==1){int z=ZB+lo;t.x(z);t.ccx(pre,z,TEST);t.cx(TEST,ON);for(int b=0;b<6;b++)if(lo>>b&1)t.cx(TEST,VB+b);t.erase(pre,z,TEST);t.x(z);return;}
 int k=vdp[n][sc.size()].split;assert(k>0);
 priority_tree(t,lo,k,pre,sc);int nxt=sc.back();sc.pop_back();vector<int> v{pre};for(int j=0;j<k;j++)v.push_back(ZB+lo+j);t.andxor(v,nxt,sc);priority_tree(t,lo+k,n-k,nxt,sc);clear_product(t,v,nxt,sc);
}
void valuation_tree(Full&t,int h,int q,bool interleaved){auto w=rangev(884,11);
 if(!h)t.x(ACT);else{t.zword(12*(2*h-2),ACT,w);t.x(ACT);}
 for(int i=0;i<q;i++)t.zword(12*(2*h+(interleaved?2*i:i)),ZB+i,w);
 priority_tree(t,0,q,ACT,w);
 for(int i=q-1;i>=0;i--)zclear(t,12*(2*h+(interleaved?2*i:i)),ZB+i,w);
 if(!h)t.x(ACT);else{t.x(ACT);zclear(t,12*(2*h-2),ACT,w);}
}
