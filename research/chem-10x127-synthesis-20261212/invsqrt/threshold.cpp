// C++17 + unsigned __int128. Exhaustive arithmetic/reversibility check; no KMB.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace std;
using u64=uint64_t;
using u128=__uint128_t;
constexpr unsigned N=3133452;
#ifdef EXTRA
constexpr unsigned extra=1; // Extra precision for e<=9 without more rotations
#else
constexpr unsigned extra=0;
#endif
constexpr u64 mask(unsigned b){return (1ULL<<b)-1;}
constexpr u128 one(unsigned b){return u128(1)<<b;}
int width(u64 x){return x ? 64-__builtin_clzll(x):0;}
u64 root(u128 q) {
  u64 a=sqrt((long double)q);
  while(u128(a)*a>q)--a;
  while(u128(a+1)*(a+1)<=q)++a;
  return a;
}
u128 reference(unsigned x){  // floor(sqrt(floor(2^130 / x))), avoiding 131 bit intermediate
  u128 q=one(126)/x,a=root(q),r=16*(q-a*a)+((one(126)%x)*16)/x;
  unsigned d=3;while((8*a+d)*d>r)--d;
  return 4*a+d;
}
// 36 bits. W is at 0..33. W's mantissa 10..32 overlaps normalized input.
// e[0..2] are temporarily at 0..2, e[3] at 35. Exception flag at 34.
constexpr int epos[4]={0,1,2,35};
u64 rotate_field(u64 w,unsigned off,unsigned n,unsigned right){
  u64 a=(w>>off)&mask(n);
  u64 b=((a>>right)|(a<<(n-right)))&mask(n);
  return w^((a^b)<<off);
}
void shift_step(u64 &w,int i,bool inverse){
  unsigned j=1<<i, len=min(34u,23+extra+2*j), pos=epos[i];
  // At j=4 the extended mantissa reaches bit 2. Bit 0 was cleared by j=1.
  auto move_control=[&](){if(extra&&i==2)w^=((w^(w>>2))&1)*5;};
  if(extra&&i==2)pos=0;
  if(!inverse)move_control();
  auto toggle=[&](){w^=u64(((w>>(34-j))&mask(j))==0)<<pos;};
  if(inverse)toggle();
  if(w>>pos&1)w=rotate_field(w,34-len,len,inverse?len-j:j);
  if(!inverse)toggle();
  if(inverse)move_control();
}
void powers(u64 &w,bool inverse){
  if(w>>34&1){
    u64 part=(((w>>35)&1)<<11)|((w>>23)&mask(11));
    u64 moved=rotate_field(part,0,12,inverse?1:11);
    w^=(((part^moved)&mask(11))<<23)|(((part^moved)>>11)<<35);
  }
}
vector<unsigned> T[2]={vector<unsigned>(1u<<23),vector<unsigned>(1u<<23)};
bool extended(u64 w){return extra && !((w>>35&1)&&(w>>1&1));} // e != 10 for legal e
void guard_digit(u64& w){
  if(!extended(w))return;
  u64 y=((w>>10)&mask(23))|(1ULL<<23);
  u64 lo=4*y-1,hi=4*y+1;
  // One possible U per reached prefix, except that saturation is handled separately.
  if(y!=mask(24)&&one(72)/(lo*lo)==one(72)/(hi*hi))w^=1ULL<<9;
}
void digit(u64 &w,unsigned k){
  unsigned n=24-k;
  unsigned s=(w>>10)&mask(23), y=(1u<<(k-1))|(s>>n);
  // only the n-1 low bits control the flip. The target bit is not a control.
  unsigned m=1u<<(n-1),b=T[extended(w)][y];
  unsigned flip=((b>>(n-1))&1)^((s&(m-1))<(b&(m-1)));
  w^=u64(flip)<<(9+n);
}
int main(){
  cout<<"extra,k,prefix_bits,cut_bits,nonlinear_ANF_monomials_full_cut\n";
  for(unsigned z=0;z<=extra;z++)for(unsigned k=1;k<=23;++k){
    unsigned count=1u<<(k-1),n=24-k;
    vector<unsigned>a(count);
    for(unsigned y=count;y<2*count;++y){
      u64 m=(u64(2*y+1)<<(n+z))-1;
      T[z][y]=a[y-count]=(unsigned(one(70+2*z)/(m*m))+1)&mask(n);
    }
    for(unsigned j=1;j<count;j*=2)
      for(unsigned i=0;i<count;++i)if(i&j)a[i]^=a[i^j];
    int terms=0;
    for(unsigned i=0;i<count;++i)terms+=(a[i]!=0&&__builtin_popcount(i)>=2);
    cout<<z<<","<<k<<","<<k-1<<","<<n<<","<<terms<<"\n";
  }
  u64 minmargin=~0ULL,worstx=0,minx=0,maxp=0,maxr=0,errs=0,diagnostic=0,powers_seen=0;
  long double worst=0;
  for(unsigned x=1;x<=N;++x){
    unsigned e=(width(x)-1)/2;
    unsigned U=x<<(20-2*e);
    u64 w=u64(x)<<10;
    for(int i=0;i<4;i++)w^=u64(e>>i&1)<<epos[i];
    w=rotate_field(w,10,22,22-(20-2*e));
    assert(((w>>10)&mask(23))==U);
    for(unsigned k=1;k<=23;k++)digit(w,k);
    guard_digit(w);
    u64 mantissa=(w>>10)&mask(23);
    unsigned z=unsigned(extra&&e<=9);
    u64 expected=(root(one(70+2*z)/U)+1)/2;
    assert(mantissa+(1u<<23)==min(expected>>z,mask(24)));
    assert((mantissa==mask(23))==(U==(1u<<20)));
    w^=u64(mantissa==mask(23))<<34;
    if((w>>34)&1){w^=mask(23)<<10; ++powers_seen;}
    w^=1ULL<<33;
    for(int i=0;i<4;++i)shift_step(w,i,false);
    assert(!(w>>35));
    powers(w,false);
    assert(!(w>>36));
    u64 g=w&mask(34);
    assert(g==((expected<<(10-e-z))&mask(34)));
    u128 r=reference(x);
    u64 target=u64((r+1)/2), tol=u64(r>>25);
    u64 delta=(g<<30)-target;
    u64 err=min(delta,u64(0)-delta);
    if(err>tol)++errs;
    if(tol-err<minmargin){minmargin=tol-err;minx=x;}
    if((long double)err/tol>worst){worst=(long double)err/tol;worstx=x;}
    diagnostic^=g*x;
    powers(w,true);
    for(int i=3;i>=0;--i)shift_step(w,i,true);
    w^=1ULL<<33;
    if(w>>34&1)w^=mask(23)<<10;
    w^=u64(((w>>10)&mask(23))==mask(23))<<34;
    guard_digit(w);
    for(int k=23;k>=1;--k)digit(w,k);
    w=rotate_field(w,10,22,20-2*e);
    unsigned recovered=(width((w>>10)&mask(22))-1)/2;
    for(int i=0;i<4;i++)w^=u64(recovered>>i&1)<<epos[i];
    assert(w==(u64(x)<<10));
    // Reference explicit floor recurrence at k=24 with normalized input.
    u64 y=root(one(68)/U), p=U*y;
    maxp=max(maxp,p);maxr=max(maxr,u64(one(68)-u128(p)*y));
  }
  cout<<setprecision(16)<<"inputs="<<N<<" errors="<<errs<<" powers="<<powers_seen
    <<" phase_checksum="<<diagnostic<<" worst_ratio="<<worst<<" worst_x="<<worstx
    <<" margin_u64="<<minmargin<<" margin_x="<<minx
    <<" raw_P_bits="<<width(maxp)<<" raw_R_bits="<<width(maxr)<<"\n";
  long double eps=acosl(-1.0L)*minmargin/ldexpl(1.L,64)/31;
  long double rot=(1+31*(.56L*log2l(1/eps)+5.3L))/4;
  cout<<"rotation_proxy="<<rot<<" break_even_paid_at_Q36_cost60127.786384860774="<<60127.786384860774L/36-rot<<"\n";
}
