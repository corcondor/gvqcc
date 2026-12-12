// Search both affine offsets of the earlier product. GF(2) truth tables.
// Original InvSqrt builder Syed Asad Ali.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
struct V{uint64_t t[5]{};V operator^(V o)const{for(int i=0;i<5;i++)o.t[i]^=t[i];return o;}
 V operator&(V o)const{for(int i=0;i<5;i++)o.t[i]&=t[i];return o;}
 int head() const{for(int i=4;i>=0;i--)if(t[i])return i*64+63-__builtin_clzll(t[i]);return -1;}};
V readv(){V x;for(auto& a:x.t)cin>>a;assert(cin);return x;}
struct Basis{V a[320]{};V reduce(V x)const{while(1){int k=x.head();if(k<0||!a[k].t[k>>6])return x;x=x^a[k];}}
 bool ins(V x){x=reduce(x);int k=x.head();if(k<0)return false;a[k]=x;return true;}
 V norm(V x)const{V y;while(1){x=reduce(x);int k=x.head();if(k<0)return y;uint64_t v=1ull<<(k%64);x.t[k/64]^=v;y.t[k/64]^=v;}}};
int main(){
 int n,k;cin>>n>>k;assert(n==11);
 vector<V>X;Basis G,C;
 for(int i=0;i<n;i++)X.push_back(readv());
 for(int i=0;i<k;i++)G.ins(readv());
 V A=readv(),U=readv(),F=readv(),t=readv();
 vector<V> D;
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
  D.push_back(X[i]&X[j]);
  for(int h=0;h<=j;h++)C.ins(X[i]&X[j]&X[h]);}
 vector<V> B(1024);
 for(int i=1;i<1024;i++)B[i]=B[i&(i-1)]^X[1+__builtin_ctz(i)];
 long totals[4]={}, shared=0, exact=0, tested=0, hits=0;
 for(int b=0;b<1024;b++){
  V p=U^(B[b]&t), f=X[6]^B[b];
  for(int d=0;d<1024;d++){
   V y=p^(f&B[d]);
   Basis c=C;
   for(auto x:D)c.ins(y&x);
   V target=c.norm(F);if(target.head()<0){totals[0]++;if(totals[0]<9)cout<<"cubic "<<b<<" "<<d<<"\n";continue;}
   Basis g=G;
   for(auto x:X)g.ins(y&x);
   g.ins(y&F);
   int coeff[320]{};int rindex=-1;vector<int> lrep;V piv[320]{},rep[320]{};Basis r;
   vector<V>ker,ls;vector<V>Y=X;Y.push_back(y);
   for(auto z:Y){
    int co=1<<++rindex;V a=A&z,h=g.norm(a);
    for(;;){int i=h.head();if(i<0){ker.push_back(a);ls.push_back(z);lrep.push_back(co);break;}
     if(!r.a[i].t[i/64]){r.a[i]=h;piv[i]=a;rep[i]=z;coeff[i]=co;break;}
     h=h^r.a[i];a=a^piv[i];z=z^rep[i];co^=coeff[i];}}
   Basis m;array<array<V,12>,12>E{};
   for(int i=0;i<int(ker.size());i++)for(int j=0;j<=n;j++){E[i][j]=c.norm(ker[i]&Y[j]);m.ins(E[i][j]);}
   if(m.reduce(target).head()>=0){totals[1]++;continue;}
   bool ok=false, strong=false;V v[12]{},ell{};
   for(unsigned i=1;i<(1u<<ker.size());i++){
    ell=ell^ls[__builtin_ctz(i)]; Basis l;for(int j=0;j<12;j++){v[j]=v[j]^E[__builtin_ctz(i)][j];l.ins(v[j]);}
    if(l.reduce(target).head()<0){
     ok=true;tested++;Basis m1;
     for(int u=0;u<12;u++)for(int z=0;z<=u;z++){V col=Y[u]&Y[z];m1.ins(col);m1.ins(ell&col);}
     for(int h=0;h<12;h++)m1.ins(A&ell&Y[h]);
     if(m1.reduce(F).head()<0){strong=true;hits++;
      int code=0;
      // The Gray code gives the kernel coefficients.
      for(int h=0;h<12;h++)if(((i^(i>>1))>>h)&1)code^=lrep[h];
      cout<<"candidate "<<b<<" "<<d<<" "<<code<<"\n";}
    }
   }
   if(strong){if(shared<10)cout<<"strong "<<b<<" "<<d<<"\n";shared++;} if(ok){totals[3]++;}else totals[2]++;
  }
 }
 for(long x:totals)cout<<x<<" ";
 cout<<"\nstrong "<<shared<<" factor hits "<<hits<<" / "<<tested<<"\n";
}
