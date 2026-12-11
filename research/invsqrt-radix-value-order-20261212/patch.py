#!/usr/bin/env python3
"""Generate mixed-radix phase circuit from the pinned #685 donor."""
from pathlib import Path
import argparse
def replace(s,a,b):
    if s.count(a)!=1:raise ValueError((a,s.count(a)))
    return s.replace(a,b)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("donor",type=Path);p.add_argument("dest",type=Path)
    a=p.parse_args();a.dest.mkdir(parents=True,exist_ok=True)
    s=(a.donor/"narrow.py").read_text()
    s=replace(s,"import json","import json\nimport os\nfrom math import prod")
    s=replace(s,"SKIP = (5, 4, 2, 1, 0, 0, 0)",'''RADIX = tuple(map(int,os.getenv("RADIX","3333333")))
SKIP = tuple(map(int,os.getenv("SKIP","5421000")))
assert len(RADIX)==len(SKIP) and all(r in (2,3) for r in RADIX)
FULL = os.getenv("FULL","0")=="1"''')
    s=replace(s,"def ternary(g, w, skip):","def ternary(g, w, skip, radix=3):")
    s=replace(s,"            if i > 0:\n                pairs.append((33,",'''            if i > 0 and radix==3:
                pairs.append((33,''')
    s=replace(s,"            for a, b in pairs:\n                g.ccx(a, b, 31)","            if not pairs:\n                continue\n            for a, b in pairs:\n                g.ccx(a, b, 31)")
    src='''    assert all(0 <= r[1] < (64 * 3**7) for r in rows)
    history = []
    for k in range(7):
        step([((r[1] >> 6) // 3**k) % 3 for r in rows], 2, k > 0)
        if k == 0:
            first_shift(g, history, False)
        ternary(g, 3**k, SKIP[k])'''
    changed='''    assert all(0 <= r[1] < (64 * prod(RADIX)) for r in rows)
    history = []
    w = 1
    weights = []
    for radix in RADIX:
        weights.append(w)
        w *= radix
    order = tuple(map(int,os.getenv("ORDER",",".join(map(str,range(len(RADIX))))).split(",")))
    assert sorted(order)==list(range(len(RADIX)))
    for k in order:
        radix, w = RADIX[k], weights[k]
        digits = [((r[1] >> 6) // w) % radix for r in rows]
        if any(digits) or RADIX==(3,)*7:
            step(digits, 2, bool(history))
            if not history:
                first_shift(g, history, False)
            ternary(g, w, SKIP[k],radix)'''
    s=replace(s,src,changed)
    lo="""    for start in range(0, 6, 3):
        step([(r[1] >> start) & 7 for r in rows], 3)
        linear(g, [31, 32, 33], [18 - start - i for i in range(3)], cuts[0])
"""
    s=replace(s,lo,"    if not FULL:\n"+"".join("    "+z+"\n" for z in lo.splitlines()))
    s=replace(s,"64 * prod(RADIX)","(1 if FULL else 64) * prod(RADIX)")
    s=replace(s,"((r[1] >> 6) // w)","((r[1] >> (0 if FULL else 6)) // w)")
    s=replace(s,"ternary(g, w, SKIP[k],radix)","ternary(g, Fraction(w,64) if FULL else w, SKIP[k],radix)")
    for label, src, default in (("C","    for start in range(0, 30, 3):",tuple(range(0,30,3))),
                                ("B","        for start in range(0, 6, 3):",(0,3)),
                                ("Q","    for start in range(0, 10, 2):",tuple(range(0,10,2)))):
        indent=src[:len(src)-len(src.lstrip())]
        vals=",".join(map(str,default))
        dst=indent+f'for start in map(int,os.getenv("{label}ORDER","{vals}").split(",")):'
        s=replace(s,src,dst)
    (a.dest/"narrow.py").write_text(s)
    q=(a.donor/"p.cpp").read_text()
    q=replace(q,'  if (strlen(skip) != 7 || strspn(skip, "0123456789") != 7)\n    return 2;', '''  const char *radix = getenv("RADIX");
  if (!radix) radix = "3333333";
  const char *mode = getenv("FIT");
  if (!mode) mode = "fold";
  const int nr = strlen(radix);
  if (strlen(skip) != size_t(nr) || strspn(skip,"0123456789") != size_t(nr)
      || strspn(radix,"23") != size_t(nr) || nr < 1) return 2;
  const bool full=getenv("FULL") && !strcmp(getenv("FULL"),"1");
  int cap=full ? 1 : 64; for (int i=0;i<nr;++i) cap*=radix[i]-'0';''')
    q=replace(q,'''    const double slope = a * (-0.5 / c - 15 * h * h / (64 * c * c * c)),
                 quad = .375 * a / (c * c) + t4 * h * h;''','''    double slope = a * (-0.5 / c - 15 * h * h / (64 * c * c * c)),
                 quad = .375 * a / (c * c) + t4 * h * h;
    if (strcmp(mode,"fold")) {
      // Interpolate the degree-2 seed at the three Chebyshev roots
      // or at the endpoints and midpoint; discrete fitting still follows.
      const double H=h*(!strcmp(mode,"roots") ? sqrt(3.)/2 : 1.);
      double plus=1/sqrt((1<<p)*(c+H));
      double minus=1/sqrt((1<<p)*(c-H));
      slope=(plus-minus)/(2*H);
      quad=(plus+minus-2*a)/(2*H*H);
    }''')
    q=replace(q,'''          for (int k = 0, w = 1; k < 7; k++, high /= 3, w *= 3) {
            // Product of the shifted residual with one digit, in {0,v,2v}.
            int omit = ((high % 3) * v) & ((1 << (skip[k] - '0')) - 1);
            if (omit)
              y -= ldexp((double)(omit * w), n0 + 10 - s - 43);
          }''','''          for (int k = 0, w = 1; k < nr; ++k) {
            const int b=radix[k]-'0';
            int omit = ((high % b) * v) & ((1 << (skip[k] - '0')) - 1);
            if (omit)
              y -= ldexp((double)omit * w, n0 + 10 - s - 43);
            high/=b;w*=b;
          }''')
    q=replace(q,'''          if (ratio < score) {''','''          if (ratio < score && a1+l-radius<cap) {''')
    q=replace(q,"          while (b) {","          while (!full && b) {")
    q=replace(q,"          int high = (a1 + i - radius) >> 6;","          int high = (a1+i-radius) >> (full ? 0 : 6);")
    q=replace(q,"            if (omit)\n              y -= ldexp((double)omit * w, n0 + 10 - s - 43);",
      """            if (full) {
              const int used=(high%b)*v-omit;
              if (used) y+=ldexp((double)used*w,n0+10-s-49);
            } else if (omit) y-=ldexp((double)omit*w,n0+10-s-43);""")
    q=replace(q,"  int radius = 2, side = radius * 2 + 1;","""  int radius = getenv("RADIUS") ? atoi(getenv("RADIUS")) : 2;
  if(radius<0 || radius>5) return 2;
  int side=radius*2+1;""")
    (a.dest/"p.cpp").write_text(q)
if __name__=="__main__":main()

