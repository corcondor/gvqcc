
// Independent GF(4096) rank completion audit, not a KMB generator.
// Inputs to the decoder are ONLY the 70 moments.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>
using namespace std;
using P=vector<int>;
int alog[8190],lg[4096];
void init(){int x=1;for(int i=0;i<4095;i++){if(i&&x==1)throw runtime_error("short field period"); if(lg[x])throw runtime_error("field");alog[i]=alog[i+4095]=x;lg[x]=i;x<<=1;if(x&4096)x^=0x1053;}if(x!=1)throw runtime_error("period");}
int m(int a,int b){return (a&&b)?alog[lg[a]+lg[b]]:0;}
int inv(int a){if(!a)throw runtime_error("inverse zero");return alog[4095-lg[a]];}
int ev(const P& a,int x){int y=0;for(auto i=a.rbegin();i!=a.rend();++i)y=m(y,x)^*i;return y;}
void trim(P&a){while(a.size()>1&&!a.back())a.pop_back();}
void axpy(P& a,const P& b,int scale,int shift=0){if(!scale)return;a.resize(max(a.size(),b.size()+shift),0);for(int i=0;i<(int)b.size();i++)a[i+shift]^=m(b[i],scale);trim(a);}
P sc(P a,int scale){for(auto&x:a)x=m(x,scale);trim(a);return a;}
int disc(const P&c,const P&s,int n){int d=0;for(int j=0;j<(int)c.size()&&j<=n;j++)d^=m(c[j],s[n-j]);return d;}
struct State{P c{1},b{1};int L=0,k=1,p=1;};
void step(State& t,const P&s,int n){int d=disc(t.c,s,n);if(!d){t.k++;return;}auto old=t.c;t.c=sc(t.c,t.p);axpy(t.c,t.b,d,t.k);if(2*t.L<=n){t.L=n+1-t.L;t.p=d;t.b=old;t.k=1;}else t.k++;}
State prefix(const P&s){State t;for(int i=0;i<68;i++)step(t,s,i);return t;}
P norm(P a){if(!a[0])throw runtime_error("zero constant");return sc(a,inv(a[0]));}
P finish(State t,const P&s,int&branch){
 if(t.L==34){
  int d=disc(t.c,s,68),f=disc(t.c,s,69);
  if(!d){if(f)throw runtime_error("illegal rank jump >35");branch=0;return norm(t.c);}
  // Fused fraction-free rank-34 -> rank-35 update:
  // d*p*C + d^2*z^k*B + (p*f+d*g)*z*C
  // where g is discrepancy of z^k B at index 69.
  int g=disc(t.b,s,69-t.k);
  P a=sc(t.c,m(d,t.p));axpy(a,t.b,m(d,d),t.k);
  axpy(a,t.c,m(t.p,f)^m(d,g),1);
  branch=1;return norm(a);
 }
 branch=2;step(t,s,68);step(t,s,69);return norm(t.c);
}
P moments(const P& pos,const P& val,int n=70){P s(n);for(int j=0;j<(int)pos.size();j++){int x=alog[pos[j]],y=val[j];for(int i=0;i<n;i++){y=m(y,x);s[i]^=y;}}return s;}
P locator(const P&pos){P a{1};for(int j:pos){P b=a;axpy(b,a,alog[j],1);a=move(b);}return a;}
P positions(mt19937_64&r,int w){P p(4095);iota(p.begin(),p.end(),0);shuffle(p.begin(),p.end(),r);p.resize(w);sort(p.begin(),p.end());return p;}
int pd(const P&pos,int j){int x=alog[pos[j]],d=1;for(int i=0;i<(int)pos.size();i++)if(i!=j)d=m(d,x^alog[pos[i]]);return d;}
P amplitudes(mt19937_64&r,const P&pos,bool singular){P v(pos.size());for(auto&x:v)x=1+r()%4095;if(singular){int t=0;for(int j=0;j<34;j++){int p=pd(pos,j);t^=inv(m(m(v[j],alog[pos[j]]),m(p,p)));}if(!t)return {};int p=pd(pos,34);v[34]=inv(m(m(t,m(p,p)),alog[pos[34]]));}return v;}
void phase_check(const P&c,const P&s,const P&pos,const P&val,mt19937_64&r){
 P omega(c.size()-1),der(c.size()-1);
 for(int i=0;i<(int)omega.size();i++){for(int j=0;j<=i;j++)omega[i]^=m(c[j],s[i-j]);if((i+1)&1)der[i]=c[i+1];}
 P p,v;int phase=0,expected=0;
 for(int j=0;j<4095;j++){int mask=r()&4095;auto it=lower_bound(pos.begin(),pos.end(),j);if(it!=pos.end()&&*it==j)expected^=__builtin_parity(unsigned(mask&val[it-pos.begin()]));
  int x=alog[4095-j];if(!ev(c,x)){int a=m(ev(omega,x),inv(ev(der,x)));p.push_back(j);v.push_back(a);phase^=__builtin_parity(unsigned(mask&a));}}
 if(p!=pos||v!=val||phase!=expected||moments(p,v)!=s)throw runtime_error("root/residue/phase");
}
int main(){
 init();mt19937_64 r(20261209);
 int branch[3]{},regular34=0,regular35=0,forced=0,phase_cases=0;
 for(int i=0;i<4096+128;i++){
  bool singular=i>=4096;int w=singular?35:34+(i&1);
  auto pos=positions(r,w);auto val=amplitudes(r,pos,singular);if(val.empty()){--i;continue;}
  auto s=moments(pos,val);auto t=prefix(s);int b;auto c=finish(t,s,b);
  State reference;for(int n=0;n<70;n++)step(reference,s,n);
  if(c!=locator(pos)||c!=norm(reference.c))throw runtime_error("locator mismatch");
  for(int n=w;n<70;n++)if(disc(c,s,n))throw runtime_error("recurrence mismatch");
  branch[b]++;if(singular){forced++;if(t.L!=35)throw runtime_error("singular prefix not rank 35");}else if(w==34)regular34++;else regular35++;
  if(i<256||singular){phase_check(c,s,pos,val,r);phase_cases++;}
 }
 int broad=0,broad_phase=0;
 for(int w=0;w<=35;w++)for(int j=0;j<32;j++){auto p=positions(r,w);auto v=amplitudes(r,p,false);auto s=moments(p,v);int b;auto c=finish(prefix(s),s,b);if(c!=locator(p))throw runtime_error("broad locator mismatch");if(j<2){phase_check(c,s,p,v,r);broad_phase++;}broad++;}
 // A concrete information-theoretic collision of first 68 moments.
 auto q=positions(r,69);P v(69);
 for(int i=0;i<69;i++)v[i]=inv(m(alog[q[i]],pd(q,i)));
 P p34(q.begin(),q.begin()+34),p35(q.begin()+34,q.end()),v34(v.begin(),v.begin()+34),v35(v.begin()+34,v.end());
 auto a=moments(p34,v34),b=moments(p35,v35);
 if(!equal(a.begin(),a.begin()+68,b.begin())||a[68]==b[68])throw runtime_error("collision construction");
 int k1,k2; if(finish(prefix(a),a,k1)!=locator(p34)||finish(prefix(b),b,k2)!=locator(p35))throw runtime_error("collision completion");
 cout<<"{\"random_weight34\":"<<regular34<<",\"random_weight35\":"<<regular35<<",\"forced_singular_H34\":"<<forced<<",\"rank34_retained\":"<<branch[0]<<",\"rank34_to35_fused\":"<<branch[1]<<",\"other_rank_prefix_fallback\":"<<branch[2]<<",\"broad_all_weight_locator_cases\":"<<broad<<",\"broad_all_weight_phase_cases\":"<<broad_phase<<",\"root_amplitude_phase_cpu_cases\":"<<phase_cases<<",\"locator_errors\":0,\"root_amplitude_phase_errors\":0,\"first68_collision\":true,\"moment69_xor\":"<<(a[68]^b[68])<<",\"moment70_xor\":"<<(a[69]^b[69])<<"}\n";
}
