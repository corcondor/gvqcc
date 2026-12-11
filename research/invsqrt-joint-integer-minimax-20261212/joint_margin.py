#!/usr/bin/env python3
"""Construct joint absolute-margin integer solver from previous schedule model."""
import argparse,math
from pathlib import Path
import numpy as np
def target(path):
    n=3133452
    a=np.empty((n,2),dtype="<u8")
    for i in range(n):
        r=math.isqrt((1<<130)//(i+1))
        a[i,0]=((r+1)//2)%(1<<64)
        a[i,1]=r>>25
    a.tofile(path)
def generate(src,dst):
    s=src.read_text()
    s=s.replace("#include <vector>","#include <vector>\n#include <fstream>\n#include <cstdint>")
    s=s.replace("  int bad = 0, seen = 0;",'''  struct Target { uint64_t theta, tol; };
  vector<Target> truth(N);
  const char *filename=getenv("EXACT_TARGET");
  if (!filename) return 8;
  ifstream in(filename,ios::binary);
  if(!in.read((char*)truth.data(),sizeof(Target)*N)) return 8;
  using I=__int128_t;
  constexpr I inf=I(1)<<100;
  ll global_best=(1LL<<60);
  int bad = 0, seen = 0;''')
    i=s.index("    double lo[2][11][11]");j=s.index("  }\n  printf(\"]",i)
    build=s[s.index("    for (int s = 0; s <= 10; s++) {",i):s.index("      for (int l = 0; l < side; l++)",s.index("    for (int s = 0; s <= 10; s++) {",i))]
    build=build.replace("vector<double> linear[11], square[11];","vector<ll> linear[11], square[11];\n      vector<I> ts,es;\n      const ll step=1LL<<(24+s);")
    build=build.replace("        double goal = ldexp(1. / sqrt(x), n0 + 10 - s);","        ts.push_back(x==1 ? I(1)<<64 : I(truth[x-1].theta));\n        es.push_back(I(truth[x-1].tol));")
    build=build.replace("double y = goal;","double y = 0;").replace("linear[i].push_back(y);","linear[i].push_back(llround(y*step));").replace("square[i].push_back(q);","square[i].push_back(llround(q*step));")
    solve=r'''    I lo[11][11][11], hi[11][11][11];
    for (int s=0;s<11;++s) for(int l=0;l<side;++l) for(int q=0;q<side;++q)
      lo[s][l][q]=-inf, hi[s][l][q]=inf;
'''+build+r'''      if (ts.empty()) continue;
      for (int l=0;l<side;++l) for(int q=0;q<side;++q) {
        I L=-inf,H=inf;
        for(size_t t=0;t<ts.size();++t) {
          I need=ts[t]+linear[l][t]-square[q][t];
          L=max(L,need-es[t]);H=min(H,need+es[t]);
        }
        lo[s][l][q]=L;hi[s][l][q]=H;
      }
    }
    auto floor_div=[](I n,I d){I q=n/d;return q-((n%d)<0);};
    int z0=0,z1=0,z2=0,z3=0;
    auto feasible=[&](ll m,bool save) {
      int best=1e9; bool ok=false;
      for(int l=0;l<side;++l) {
        if(a1+l-radius<0 || a1+l-radius>=cap)continue;
        ll L[2][11],H[2][11];
        for(int u=0;u<2;++u)for(int q=0;q<side;++q) {
          I lb=0,ub=(1LL<<30)-1;
          for(int s=u;s<11;s+=2) {
            if(lo[s][l][q]==-inf)continue;
            I step=I(1)<<(24+s);
            lb=max(lb,-floor_div(-(lo[s][l][q]+m),step));
            ub=min(ub, floor_div(hi[s][l][q]-m,step));
          }
          L[u][q]=ll(lb);H[u][q]=ll(ub);
        }
        for(int q=0;q<side;++q)for(int r=0;r<side;++r) {
          const ll A=max(L[0][q],L[1][r]),B=min(H[0][q],H[1][r]);
          if(A>B)continue;
          if(!save)return true;
          ok=true;
          int dist=abs(l-radius)+abs(q-radius)+abs(r-radius);
          if(dist<best){best=dist;z0=(A+B)/2;z1=a1+l-radius;
                        z2=a2[0]+q-radius;z3=a2[1]+r-radius;}
        }
      }
      return ok;
    };
    ll lower=-(1LL<<56),upper=1LL<<50;
    if(!feasible(lower,false))return 9;
    while(lower<upper) {
      ll m=lower+(upper-lower+1)/2;
      if(feasible(m,false))lower=m;else upper=m-1;
    }
    if(!feasible(lower,true))return 10;
    if(feasible(lower+1,false))return 11;
    global_best=min(global_best,lower);
    bad+=lower<=0;
    fprintf(stderr,"row=%d margin_ticks=%lld L=%d Q0=%d Q1=%d\n",idx,lower,z1,z2,z3);
    printf("[%d,%d,%d,%d]%s\n",z0,z1,z2,z3,idx==127?"":",");
'''
    s=s[:i]+solve+s[j:]
    s=s.replace('  if (seen != N)',r'  fprintf(stderr,"exact modeled min_margin_ticks=%lld\n",global_best);'+"\n"+'  if (seen != N)')
    dst.write_text(s)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("base",type=Path);p.add_argument("--out",type=Path,required=True);p.add_argument("--target",type=Path,required=True);a=p.parse_args()
    generate(a.base,a.out)
    if not a.target.exists():target(a.target)

