// Independent mathematical raw-syndrome RS reference, not a submitted KMB.
#include <array>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
#include <stdexcept>
using namespace std;
constexpr int F=4096, M=4095, S=70;
int E[2*M],L[F];
int rawmul(int a,int b){int z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&F)a^=0x1053;}return z;}
void init(){int p=1;fill(L,L+F,-1);for(int i=0;i<M;i++){if(L[p]>=0)throw runtime_error("nonprimitive basis");L[p]=i;E[i]=E[i+M]=p;p=rawmul(p,2);}if(p!=1)throw runtime_error("bad field");}
inline int mul(int a,int b){return a&&b?E[L[a]+L[b]]:0;}
inline int inv(int a){if(!a)throw runtime_error("zero inverse");return E[M-L[a]];}
inline int powf(int a,int e){return !e?1:!a?0:E[(L[a]*e)%M];}
int trace(int a){int s=0;for(int i=0;i<12;i++){s^=a;a=mul(a,a);}if(s>1)throw runtime_error("trace");return s;}
using Poly=array<int,S+1>;
int deg(const Poly&a){for(int i=S;i>=0;--i)if(a[i])return i;return -1;}
struct Counts{uint64_t mul=0, inv=0, zero=0, swaps=0;};
struct BM{Poly c{},b{};int scale=1,l=0,m=1;Counts count;BM(){c[0]=b[0]=1;}};
void step(BM&r,const array<int,S>&s,int n,bool projective){
 int d=0;for(int i=0;i<=r.l;i++){d^=mul(r.c[i],s[n-i]);r.count.mul++;}
 if(!d){r.count.zero++;r.m++;return;}
 if(!r.scale)throw runtime_error("zero last discrepancy");
 auto prev=r.c;int db=deg(r.b);
 if(projective){for(int i=0;i<=r.l;i++){r.c[i]=mul(r.scale,r.c[i]);r.count.mul++;}for(int j=0;j<=db;j++){r.c[j+r.m]^=mul(d,r.b[j]);r.count.mul++;}}
 else{int t=mul(d,inv(r.scale));r.count.inv++;r.count.mul++;for(int j=0;j<=db;j++){r.c[j+r.m]^=mul(t,r.b[j]);r.count.mul++;}}
 if(2*r.l<=n){r.l=n+1-r.l;r.b=prev;r.scale=d;r.m=1;r.count.swaps++;}else r.m++;
 if(!r.c[0])throw runtime_error("zero projective chart");
}
bool equal_projective(const Poly&a,const Poly&b){for(int i=0;i<=S;i++)if(mul(a[i],b[0])!=mul(b[i],a[0]))return false;return true;}
int eval(const Poly&a,int x,int d){int z=0;for(int i=d;i>=0;i--)z=mul(z,x)^a[i];return z;}
Poly evalpoly(const Poly&c,const array<int,S>&s){Poly w{};int d=deg(c);for(int i=0;i<S;i++)for(int j=0;j<=min(i,d);j++)w[i]^=mul(c[j],s[i-j]);return w;}
int deriv(const Poly&a,int x,int d){int z=0;for(int i=d;i>=1;i--)z=mul(z,x)^((i&1)?a[i]:0);return z;}
int main(int argc,char**argv){init();int N=argc>1?atoi(argv[1]):4096;mt19937 rng(20261201);Counts A{},B{};int errors=0,rounds=0,degerr=0,evalerr=0,phaseerr=0,rooterr=0;int minw=35,maxw=0;vector<int> perm(M);iota(perm.begin(),perm.end(),1);
 for(int t=0;t<N;t++){
   int w=t<36?t:(t%4==0?35:rng()%36); minw=min(minw,w);maxw=max(maxw,w);
   shuffle(perm.begin(),perm.end(),rng);vector<int> val(F),mask(F);array<int,S> syn{};
   for(int i=0;i<w;i++){int a=perm[i],v=1+rng()%M;val[a]=v;int p=v;for(int k=0;k<S;k++){syn[k]^=p;p=mul(p,a);}}
   for(int a=1;a<F;a++)mask[a]=rng()%F;
   BM x,y;for(int n=0;n<S;n++){step(x,syn,n,false);step(y,syn,n,true);rounds++;if(x.l!=y.l||x.m!=y.m||!equal_projective(x.c,y.c)||!equal_projective(x.b,y.b)||mul(y.scale,x.b[0])!=mul(x.scale,y.b[0]))errors++;}
   if(y.l!=w||deg(y.c)!=w)degerr++;
   auto om=evalpoly(y.c,syn);for(int j=w;j<S;j++)if(om[j])evalerr++;
   int phase=0,want=0,roots=0;
   for(int a=1;a<F;a++){int z=inv(a);want^=trace(mul(mask[a],val[a]));if(eval(y.c,z,w)==0){roots++;int d=deriv(y.c,z,w);if(!d){rooterr++;continue;}int got=mul(a,mul(eval(om,z,w-1),inv(d)));if(got!=val[a])rooterr++;phase^=trace(mul(mask[a],got));}else if(val[a])rooterr++;}
   if(roots!=w)rooterr++;if(phase!=want)phaseerr++;
   A.mul+=x.count.mul;A.inv+=x.count.inv;A.zero+=x.count.zero;A.swaps+=x.count.swaps;
   B.mul+=y.count.mul;B.inv+=y.count.inv;B.zero+=y.count.zero;B.swaps+=y.count.swaps;
 }
 int mu=1;while(trace(mu)!=1)mu++;
 array<uint64_t,F> n6{},n3{},n2{};uint64_t norm_errors=0;
 int pow6[F],pow3[F],pow2[F],sq[F],msq[F];for(int x=0;x<F;x++){pow6[x]=powf(x,65);pow3[x]=powf(x,585);pow2[x]=powf(x,1365);sq[x]=mul(x,x);msq[x]=mul(mu,sq[x]);}
 for(int a=0;a<F;a++)for(int b=0;b<F;b++){int z=sq[a]^mul(a,b)^msq[b];int u=pow6[z],v=pow3[z],w=pow2[z];n6[u]++;n3[v]++;n2[w]++;norm_errors+=((u==0)!=(a==0&&b==0))||((v==0)!=(a==0&&b==0))||((w==0)!=(a==0&&b==0));}
 auto hist=[](const array<uint64_t,F>&h){uint64_t low=UINT64_MAX,hi=0;int nonzero=0;for(int i=1;i<F;i++)if(h[i]){nonzero++;low=min(low,h[i]);hi=max(hi,h[i]);}cout<<"{\"zero_count\":"<<h[0]<<",\"nonzero_values\":"<<nonzero<<",\"min_fiber\":"<<low<<",\"max_fiber\":"<<hi<<"}";};
 cout<<"{\"model\":\"independent classical RS full raw-syndrome model, not official KMB\",\"cases\":"<<N<<",\"rounds\":"<<rounds<<",\"weight_min\":"<<minw<<",\"weight_max\":"<<maxw<<",\"round_projective_errors\":"<<errors<<",\"degree_errors\":"<<degerr<<",\"evaluator_tail_errors\":"<<evalerr<<",\"root_value_errors\":"<<rooterr<<",\"phase_errors\":"<<phaseerr<<",\"normal_mul\":"<<A.mul<<",\"normal_inv\":"<<A.inv<<",\"projective_mul\":"<<B.mul<<",\"projective_inv\":"<<B.inv<<",\"zero_discrepancy_rounds\":"<<B.zero<<",\"swap_rounds\":"<<B.swaps<<",\"norm_mu\":"<<mu<<",\"norm_elements\":16777216,\"norm_errors\":"<<norm_errors<<",\"GF64\":";hist(n6);cout<<",\"GF8\":";hist(n3);cout<<",\"GF4\":";hist(n2);cout<<"}\n";
 return errors||degerr||evalerr||rooterr||phaseerr||norm_errors;
}
