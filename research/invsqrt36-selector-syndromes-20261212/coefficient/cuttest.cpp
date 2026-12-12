#include<immintrin.h>
#include<bits/stdc++.h>
using namespace std; using U=uint64_t; using V=unsigned;
inline int z(U x){return __builtin_ctzll(x);} inline int wt(U x){return __builtin_popcountll(x);} 
struct M{U w[64]={}; bool add(U x){while(x){int i=z(x); if(!w[i]){w[i]=x; return true;}x^=w[i];}return false;} bool has(U x){while(x){int i=z(x); if(!w[i])return false;x^=w[i];}return true;}};
struct Q{V a,b;}; vector<Q> P[9];int n=0;V a0[128],b0[128];
V rank2[1<<21];
struct Solver{U X[9],L[512],R[2667],Z[30],c,f;V A[64];int stats[5]={};
 bool one(U y,bool extra=false,U r=0){
  U w[9],mask=0;
  int h=0; U b=y;
  for(int j=0;j<8+extra;j++){
   U x=(j==8?r:X[j]) & y;
   for(int i=0;i<h;i++){auto z=w[i];if((x&z)&(-z))x^=z;}
   if(!x)continue;
   U m=x&-x;
   for(int i=0;i<h;i++)if(w[i]&m)w[i]^=x;
   int i=h++;while(i&&m<(w[i-1]&-w[i-1])){w[i]=w[i-1];i--;} w[i]=x;mask|=m;
  }
  U t[512];t[0]=0;
  for(int i=0;i<h;i++)for(int j=0;j<1<<i;j++)t[(1<<i)+j]=t[j]^w[i];
  U e=f&y; e^=t[_pext_u64(e,mask)];if(!e)return 1;
  for(int i=0;i<2667;i++){U x=R[i]&y;if((x^t[_pext_u64(x,mask)])==e)return 1;}
  if(extra)for(int i=1;i<128;i++)for(int j=0;j<128;j++)if((i^j)>j){U x=(L[2*j]^r)&L[2*i]&y;if((x^t[_pext_u64(x,mask)])==e)return 1;}
  return 0;
 }
 bool nonlinear(){ // T=1+D. (F+M)*T=0
  const int D=29;
  int nz=0; for(int i=0;i<8;i++)Z[nz++]=X[i];for(int i=1;i<8;i++)for(int j=1;j<i;j++)Z[nz++]=X[i]&X[j];assert(nz==D);
  M all; for(int i=0;i<D;i++)all.add(Z[i]);if(all.has(f))return true;
  for(U t=c;t;t&=t-1){int p=z(t);V m=0;for(int i=0;i<D;i++)m|=V(Z[i]>>p&1)<<i;A[p]=m;}
  for(int u=0;u<256;u++){
   V B[D]={};U y=f^L[u];int h=D;
   for(U t=y;t;t&=t-1){V x=A[z(t)];while(x){int i=z(x); if(!B[i]){B[i]=x;h--;break;}x^=B[i];}}
   if(h>17){ // small support, enumerate all shapes
    for(int j=0;j<2667;j++)for(int l=0;l<256;l++){U t=R[j]^L[l];if(!(t&y)&&one(c^t))return true;}
    continue;}
   V K[D]={};int l=0;
   for(int q=D-1;q>=0;q--)if(!B[q]){V b=1u<<q;for(int i=q-1;i>=0;i--)if(__builtin_parity(b&B[i]))b|=1u<<i;K[l++]=b;}
   V b=0;
   for(int i=1;i<(1<<l);i++){
    b^=K[z(i)];if(!rank2[b>>8])continue;U t=0;for(V x=b;x;x&=x-1)t^=Z[z(x)];
    if(one(c^t))return 1;
   }
  }
  return 0;
 }
 bool linear(){
  for(int u=2;u<256;u++){
   U b=L[u],a=c^b; M m;for(int j=0;j<8;j++)m.add(a&X[j]);
   if(m.has(f&a)){ // allow two AND on b, not yet exact
    for(int j=0;j<2667;j++)if(one(b,true,R[j]))return 1;
    continue;}
   if(!one(a))continue;
   for(int j=0;j<2667;j++)if(m.has((f^R[j])&a)&&one(b,true,R[j]))return 1;
  }
  return 0;
 }
 int run(){
  // X[0] constant; L indexed by 1=constant. use swapped L indexing in one
  L[0]=0;for(int i=1;i<256;i++)L[i]=L[i&(i-1)]^X[z(i)];
  for(int j=0;j<2667;j++)R[j]=L[P[7][j].a*2]&L[P[7][j].b*2];
  if(nonlinear())return 1;
  if(linear())return 2;
  return 0;
 }
};
int main(int argc,char**argv){while(cin>>a0[n]>>b0[n])n++;
 for(int d=6;d<9;d++)for(int i=1;i<1<<d;i++)for(int j=i+1;j<1<<d;j++)if(j<(i^j))P[d].push_back({V(i),V(j)});
 for(auto [a,b]:P[7]){V k=0,m=0;for(int i=0;i<7;i++)for(int j=0;j<i;j++)m|=(((a>>i&b>>j)^(a>>j&b>>i))&1)<<k++; rank2[m]++;}rank2[0]=1;
 int from=argc>1?atoi(argv[1]):0, to=argc>2?atoi(argv[2]):127;
 for(int i0=from;i0<to;i0++){int u=vector<int>{106,129,32,212,111,122,146,149,83,218,92,228,102,115,246,127,133,147,161,43,49,194,68,198,202,82,86,94,226,108,114,247,131,16,27,37,41,182,185,195,199,77,227,101,105,110,116,245,254,4,7,8,137,17,25,156,159,162,166,40,50,179,180,53,183,187,188,191,64,197,76,85,216,219,93,223,96,103,104,107,121,252,2,6,10,139,140,13,14,143,20,150,23,24,154,157,158,163,164,167,42,172,45,46,175,48,56,186,189,190,65,200,73,203,78,207,80,209,87,217,97,109,112,241,120,123,253}[i0];
  Solver s{};int k=0;
  for(int j=0;j<n;j++)if(__builtin_parity(a0[j]&u)==(u>>7)){
   U t=1ull<<k++;s.c|=t;if(b0[j])s.f|=t;int a=1;for(int i=0;i<7;i++)if(i!=z(u))if((a0[j]>>i&1)?(s.X[a]|=t,true):true)a++;
  }
  s.X[0]=s.c;
  for(int m=0;m<128;m++){s.L[m]=0;for(int i=0;i<7;i++)if(m>>i&1)s.L[m]^=s.X[i];}
  mt19937 gen(u);
  for(int k=0;k<2;k++){
   auto [a,b]=P[6][gen()%651];s.X[7]=s.L[a*2]&s.L[b*2];
   U L[1024]={};
   for(int i=1;i<256;i++)L[i]=L[i&(i-1)]^s.X[z(i)];
   for(int d: {256,512}){
     U r=L[gen()%d]&L[gen()%d];
     for(int j=0;j<d;j++)L[j+d]=r^L[j];
   }
   s.f=(L[gen()%1024]&L[gen()%1024])^L[gen()%1024];
   if(!s.run()){cerr<<"FAIL "<<u<<' '<<k<<endl;return 1;}
  }
 }
 cout<<"cuts positive control PASS"<<endl;
}
