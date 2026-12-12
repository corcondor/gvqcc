#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
U W[128],P[651],C[42],Q[22];
struct B{
 U w[64]={};
 int add(U x){while(x){int j=__builtin_ctzll(x);if(!w[j]){w[j]=x;return 1;}x^=w[j];}return 0;}
 bool test(U x){while(x){int j=__builtin_ctzll(x);if(!w[j])return false;x^=w[j];}return true;}
};
// Necessary test for six-variable partial Boolean functions with at most
// three AND gates and free affine operations. Passing may be a false positive.
bool size3(U m,U f){

 if(__builtin_popcountll(m)<=18)return true; // relaxed
 U X[7]={m};
 for(int j=0;j<6;j++)X[1+j]=W[1<<j]&m;
 B G,H;
 for(int j=0;j<22;j++)G.add(Q[j]&m);
 if(G.test(f))return true;
 for(int j=0;j<42;j++)H.add(C[j]&m);
 bool low=H.test(f);
 // If D depends only on X, F must be at most quadratic on D=0.
 int heads[128],k=0;
 for(int j=1;j<128;j++)if(j!=64){
  U y=m&~W[j];
  B R;
  for(int l=0;l<22;l++)R.add(Q[l]&y);
  if(R.test(f&y))heads[k++]=j;
 }
 for(int i=0;i<651;i++){
  U p=P[i]&m;
  if(!low){
   // Any degree-4 terms must arise as P times a quadratic.
   B R=H;
   for(int l=7;l<22;l++)R.add(p&Q[l]);
   if(!R.test(f))continue;
  }else{
   // Includes the case of independent second and third gates using X,P.
   B R=G;for(U x:X)R.add(p&x);
   if(R.test(f)){return true;}
  }

  // D is either a nonconstant affine form (heads), or P plus any affine form.
  // In the second case P is affine in X on each fiber of D.
  for(int j=-k;j<128;j++){
   U y=j<0?(m&W[heads[-j-1]]):((p^W[j])&m);
   U z=m^y;
   { // F=(Q+L)D+M, where L,D,M are affine in X,P.  On z={D=0}, F=M.
    B T;for(U x:X)T.add(z&x);if(j<0)T.add(z&p);
    if(!T.test(f&z))continue;
   }
   // On y={D=1}, F=Q+L+M, one product and affine combinations of X,P.
   U t=f&y;
   B A;for(U x:X)A.add(y&x);
   if(j<0)A.add(p&y);
   if(A.test(t))return true;
   B J=A;
   for(int l=7;l<22;l++)J.add(Q[l]&y);
   if(j<0)for(U x:X)J.add(p&x&y);
   if(!J.test(t))continue;

   for(int l=1;l<(j<0?128:64);l++){
     B T=A;U z=(W[l&63]^(l&64?p:0))&y;
     for(U x:X)T.add(z&x);
     if(j<0)T.add(z&p);
     if(T.test(t))return true;
   }
  }
 }
 return false;
}
int xs[256],n;
void init(){
 for(int x=0;x<64;x++)for(int u=0;u<128;u++)if(__builtin_parity(u&(x+64)))W[u]|=1ULL<<x;
 int i=0;
 for(int x=1;x<64;x++)for(int y=x+1;y<64;y++)if((x^y)>y){P[i++]=W[x]&W[y];}
 assert(i==651);i=0;
 for(int d=0;d<=3;d++)for(int x=0;x<64;x++)if(__builtin_popcount(x)==d){
  U v=~0ull;for(int j=1;j<64;j*=2)if(j&x)v&=W[j];
  if(i<22)Q[i]=v;C[i++]=v;
 }
 assert(i==42);
 U m[4],f[4];for(U&x:m)cin>>hex>>x;for(U&x:f)cin>>hex>>x;
 for(int j=0;j<256;j++)if(m[j>>6]>>(j&63)&1)xs[n++]=j+256*((f[j>>6]>>(j&63))&1);
 assert(n==191);
}
int main(){
 init();
 int num=0;
 for(int u=1;u<256;u++)for(int v=u+1;v<256;v++)if((u^v)>v){
  // Pivot columns are highest set bits.
  int a=31-__builtin_clz(u),b=31-__builtin_clz(v);
  U m[4]={},f[4]={};
  for(int j=0;j<n;j++){
    int x=xs[j],k=__builtin_parity(x&u)+2*__builtin_parity(x&v);
    int z=x&255;
    z=(z&((1<<b)-1))|((z>>(b+1))<<b);z=(z&((1<<a)-1))|((z>>(a+1))<<a);
    m[k]|=1ULL<<z;
    if(x>>8)f[k]|=1ULL<<z;
  }
  int k=0;
  for(int l=0;l<4;l++)if(size3(m[l],f[l]))k|=1<<l;
  cout<<u<<" "<<v<<" "<<k<<"\n";
  num++;
 }
 assert(num==10795);
}
