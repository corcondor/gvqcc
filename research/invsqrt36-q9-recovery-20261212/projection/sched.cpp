#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
inline int hi(U x){return 63-__builtin_clzll(x);}
inline int lo(int x){return __builtin_ctz(x);}
struct B{
 U A[64]={},R[64]={};U kern[64];int n=0;
 void add(U x,U v=0){while(x){int h=hi(x);if(!A[h]){A[h]=x;R[h]=v;return;}x^=A[h];v^=R[h];}if(v)kern[n++]=v;}
 U sol(U x){U v=0;while(x){int h=hi(x);if(!A[h])return -1;x^=A[h];v^=R[h];}return v;}
};
struct H{
 unsigned char a[9]={};int n=0;
 int red(int v)const{while(v&&a[hi(v)])v^=a[hi(v)];return v;}
 void add(int v){if((v=red(v)))a[hi(v)]=v,n++;}
 bool covers(const H& y)const{for(int i=0;i<8;i++)if(y.a[i]&&red(y.a[i]))return false;return true;}
};
U f[16],V[8192],G[128],z,dlt,res;int c1[8],c2[8],basis[8],cv[256],out,id,di,pa,pb,pc,pe,kind;
const __uint128_t F=(__uint128_t(0x5fa07e85e85e0785ULL)<<64)|0xe1e1e1871c719cccULL;
long long tries=0,hits=0,tried[10];U decom;
int runsteps=0;
H desired[256]; int stamp[256];
const H& goal(int k){
 if(stamp[k]!=tries){
  stamp[k]=tries;auto&f=desired[k];f=H();f.add(k&out);
  for(int j=0;j<8;j++)if(!(k>>j&1)){f.add(k&c1[j]);f.add(k&c2[j]);}
 }
 return desired[k];
}
void go(int k,H A){
 int dep=__builtin_popcount(k);
 tried[dep]++;
 if(k==255){
  hits++;
  cout<<id<<" "<<di<<" "<<decom<<" ";
  for(int i=0;i<7;i++)cout<<cv[A.a[i]]<<" ";
  cout<<"\n";return;
 }
 for(int j=0;j<8;j++)if(!(k>>j&1)&&((c1[j]|c2[j])&~k)==0){
  int t=k^(1<<j);auto&b=goal(t);if(b.n>4)continue;
  if(dep<4){H h=A;h.add(1<<j);go(t,h);continue;}
  H must;must.add(c1[j]);must.add(c2[j]);int u=-1;
  for(int i=0;i<8;i++){
    int x=b.a[i];if(!(x>>j&1))must.add(x);else if(u<0)u=x;else must.add(x^u);
  }
  if(must.n>3)continue;
  int rem[4],r=0;H h=must;for(int i=0;i<8;i++)if(A.a[i]&&h.red(A.a[i])){rem[r++]=A.a[i];h.add(A.a[i]);}
  if(r+must.n!=4)abort();
  for(int p=0;p<r;p++)for(int w=0;w<(1<<p);w++){
    H N=must;for(int i=0;i<r;i++)if(i!=p)N.add(rem[i]^((w>>i&1)?rem[p]:0));
    if(u>=0){N.add(u);go(t,N);}
    else{H n=N;n.add(1<<j);go(t,n);N.add(rem[p]^(1<<j));go(t,N);}
  }
 }
}
int c0[16],d0[16],m0[16],raw[256];
void begin(){
 B P;P.add(-1,1<<13);for(int i=0;i<6;i++)P.add(f[i],1<<i);
 for(int j=0;j<5;j++){
   int idx=6+j;
   bool ok=0;
   for(int a=1;a<(32<<j);a++){
     B Q=P;for(int k=0;k<idx;k++)Q.add(f[k]&V[a],U(1)<<(14+k));
     U v=Q.sol(f[idx]);if(v!=U(-1)){
       int b=v>>14;P.add(f[idx],1<<idx);
       c0[j]=a;d0[j]=b;m0[j]=P.sol(V[a]&V[b]);
       ok=1;break;
     }
   }if(!ok)abort();
 }
 int tag=P.sol(dlt)>>6&31;
 c0[5]=pa;d0[5]=pb;m0[5]=2048;
 U p=V[pa]&V[pb];U r=V[pc&2047]^-(U)(pc>>11);
 U q=kind?p&r:r&V[pe];U t=res^q^(kind?0:p);
 B Q;Q.add(-1,1<<13);
 for(int k=0;k<11;k++)Q.add(f[k],1<<k);
 if(kind)Q.add(p,1<<11);
 for(int k=0;k<11;k++)if(!(k>=6&&tag==(1<<(k-6))))Q.add(f[k]&dlt,U(1)<<(14+k));
 if(kind){Q.add(p&dlt,U(1)<<25);for(int k=0;k<11;k++)Q.add(f[k]&r,U(1)<<(26+k));}
 U w=Q.sol(t);if(w==U(-1))return;
 assert(Q.n<20);
 for(int count=0;count<(1<<Q.n);count++){
   if(count)w^=Q.kern[lo(count)];
   c0[6]=pc&2047;d0[6]=kind?2048|(w>>26):pe;m0[6]=4096;
   c0[7]=tag<<6;d0[7]=w>>14&4095;m0[7]=16384;
   int o=128|64|(w>>6&63)|(kind?0:32);
   for(int i=1;i<256;i++){int j=lo(i);int t=(m0[j]>>6)&127;if(j==7)t=128;cv[i]=cv[i&(i-1)]^t;raw[cv[i]]=i;}
   for(int i=0;i<8;i++){c1[i]=raw[c0[i]>>6];c2[i]=raw[d0[i]>>6];}
   out=raw[o];decom=w;tries++;go(0,H());
 }
}
int main(){
 for(int i=0;i<6;i++)for(int j=0;j<64;j++)f[i]|=U(j>>i&1)<<j;
 while(cin>>di){
   for(int i=6;i<11;i++)cin>>f[i];
   cin>>pa>>pb>>pc>>pe>>kind;
   for(int j=1;j<2048;j++)V[j]=V[j&(j-1)]^f[lo(j)];
   int k=hi(di);res=dlt=0;
   for(int j=0;j<64;j++){int x=j+(j&~((1<<k)-1));res|=U(F>>x&1)<<j;dlt|=U((F>>x^F>>(x^di))&1)<<j;}
   begin();id++;
   if(id%5000==0){cerr<<id<<" "<<tries<<" "<<hits<<" "<<clock()*1./CLOCKS_PER_SEC<<"\n";cout.flush();}
 }
 cerr<<id<<" "<<tries<<" "<<hits<<"\n";for(auto n:tried)cerr<<n<<" ";cerr<<"\n";
}
