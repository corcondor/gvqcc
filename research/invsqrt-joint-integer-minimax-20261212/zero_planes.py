#!/usr/bin/env python3
"""Specialize constant-phase schedule on provably zero loaded bit planes."""
import argparse
from pathlib import Path
WRAPPER=r'''
class ZeroConstant:
    # At the entry of a constant slice, aux q26..30 are clean and
    # q31..33 contain the three loaded coefficient bits.
    def __init__(self,g,zeros):
        self.g=g;self.zs=set(zeros)
    def cx(self,a,b):
        if a in self.zs:return
        self.g.cx(a,b);self.zs.discard(b)
    def ccx(self,a,b,c):
        if a in self.zs or b in self.zs:return
        self.g.ccx(a,b,c);self.zs.discard(c)
    def cswap(self,a,b,c):
        if a in self.zs or (b in self.zs and c in self.zs):return
        self.g.cswap(a,b,c); self.zs.discard(b);self.zs.discard(c)
    def erase(self,a,b,c):
        if c in self.zs and (a in self.zs or b in self.zs):return
        self.g.erase(a,b,c);self.zs.add(c)
    def z(self,a,theta):
        if a not in self.zs:self.g.z(a,theta)
'''
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("base",type=Path);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
s=a.base.read_text()
needle="def flag(g, i, release):"
assert s.count(needle)==1
s=s.replace(needle,WRAPPER+"\n"+needle)
needle="        constant(g, [31, 32, 33], [30 - start - i for i in range(3)])"
assert s.count(needle)==1
s=s.replace(needle,"""        zeros={31+i for i in range(3) if not any((r[0]>>(start+i))&1 for r in rows)}
        view=ZeroConstant(g, zeros | set(range(26,31))) if zeros else g
        constant(view, [31, 32, 33], [30 - start - i for i in range(3)])""")
a.out.write_text(s)
