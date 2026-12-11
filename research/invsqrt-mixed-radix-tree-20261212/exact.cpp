// Exact arithmetic check of screening results for EDGE=233, DROP=3.
// No gate simulation. Uses the same quadratic grouping as the fitter.
// The actual KMB has a separate independent packed Boolean replay.
#define EXACT_REPLAY
#include "fit.cpp"
#include <cstdint>
#include <iostream>
#include <string>
using U = uint64_t;
struct Target { U y, t; };
static Target reference_table[N+1];
static vector<array<U,10>> plane[11];

int main() {
  const int extra[4]={0,2,3,3};
  init(extra,3);
  if (fread(reference_table+1,sizeof(Target),N,stdin)!=N) return 1;
  for(int s=0;s<=10;s++) {
    for(const auto &entry:allD[s]) {
      array<U,10> row{};
      for(int z=0;z<10;z++) row[z]=(U)llround(ldexp(entry.sq[z],24+s));
      plane[s].push_back(row);
    }
  }
  string rad,sk;
  while(cin>>rad>>sk) {
    if(rad.size()!=sk.size()) return 2;
    long long margin=1LL<<62;
    double worst=-1;
    int fail=0, first=0, worst_x=0, seen=0, min_x=0;
    for(int idx=0;idx<128;idx++) {
      int c0,b,c2[2];
      if(!(cin>>c0>>b>>c2[0]>>c2[1])) return 3;
      int p=idx>>6,j=idx&63;
      const int size=1<<(*max_element(sk.begin(),sk.end())-'A');
      vector<ll> omitted(size,0);
      int w=1;
      for(int k=0;k<(int)rad.size();k++) {
        int r=rad[k]-'0', mask=(1<<(sk[k]-'A'))-1;
        int d=b/w%r;
        for(int i=0;i<size;i++) omitted[i]+=(ll)w*((d*i)&mask);
        w*=r;
      }
      if (b>=w) return 4;
      for(int s=0;s<=10;s++) {
        int shift=2*s+1-p;
        for(int n=0;n<(int)plane[s].size();n+=2-p) {
          int D=n<<(2*s), raw=(1<<21)+(j<<15)+D;
          if(raw&((1<<shift)-1)) continue;
          int x=raw>>shift;
          if(x>N) continue;
          int v=D<<(s&7);
          U phase=((U)c0<<(24+s))-((U)((ll)b*v-omitted[v&(size-1)])<<15);
          for(int t=c2[s&1];t;t&=t-1) phase+=plane[s][n][__builtin_ctz(t)];
          U d=phase-reference_table[x].y;
          U err=min(d,0-d), allowed=reference_table[x].t;
          if(err>allowed) {
            if(!fail||first>x) first=x;
            fail++;
          }
          ll m=(ll)allowed-(ll)err;
          if(m<margin) { margin=m; min_x=x; }
          double ratio=(double)err/(double)allowed;
          if(ratio>worst || (ratio==worst && x<worst_x)) {
            worst=ratio;
            worst_x=x;
          }
          seen++;
        }
      }
    }
    if(seen!=N) return 5;
    printf("%d %d %.17g %d %lld %d\n",fail,first,worst,worst_x,margin,min_x);
  }
}
