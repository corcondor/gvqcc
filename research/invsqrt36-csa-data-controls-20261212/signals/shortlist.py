"""Admissible preliminary filter for the monotone erasure shortlist, classwise transposition model."""
from bridge import btest,canon
from full import *
from pathlib import Path
import sys
sys.path.append('../adaptive')
import query as A
import bridge
from functools import cache
bridge.cuts=cache(bridge.cuts)
def screen():
 for j,S in A.candidates():
  for U in sorted(S):
   cost=j+1+A.get(U,0)[0]
   if cost>=10.125:continue
   W=canon([A.truth(x)for x in U]+[1023])
   assert len(W)==5+j
   keep=[next(btest(k,W,True),None) is not None for k in (2,3)]
   print('B',j+1,cost,W,keep,flush=True)
   if all(keep):yield j+1,cost,W
def run():
 Z=list(screen());print('after B',len(Z),flush=True)
 if not Z:return
 from test import Ctest
 for n,v,W in Z:
  print('C',n,v,W,flush=True)
  Ctest([W])
if __name__=="__main__":run()
