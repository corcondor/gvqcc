import post
from allprod import *
import tempfile,shutil,subprocess,pathlib
from pathlib import Path
def decomp(U):
 # find one ordered straight-line program, with the prescribed outputs last
 P=list(planes(U))
 def rec(R,E):
  if len(E)==9:
   yield E;return
  b=bs(R)
  for a,t,w in P:
   va,ma=add(b,ev(a,U));vt,mt=add(b,ev(t,U))
   if va or vt:continue
   prod=ev(a,U)&ev(t,U)
   if not add(b,prod)[0]:continue
   z=ev(w,U) if len(E)<5 else U[8+len(E)]
   if len(E)<5 and w>=8192:continue
   diff,mc=add(b,prod^z)
   if not diff:yield from rec(R+[z],E+[[ma,mt,mc]])
 return next(rec(U[:8],[]))
G=[]
for V,s in post.seen.items():
 if s.startswith('orig'):continue
 U=post.original[V]
 assert cn(U)==V
 G.append(decomp(U))
 X,O=cols(G[-1])
 assert len(X)==17 and cn(X)==V and X[13:]==U[13:]
 print('program',s,G[-1],flush=True)
json.dump(G,open('extra_gates.json','w'))
with tempfile.TemporaryDirectory()as t:
 t=Path(t)
 shutil.copytree('../denominator',t,dirs_exist_ok=True)
 shutil.copyfile('extra_gates.json',t/'sol_gates.json')
 shutil.copy2('planes',t/'planes')
 p=t/'prewalk.py'
 p.write_text(p.read_text().replace('for n in [0,1,3]:make(n)','for n in range(4):make(n)'))
 for f in ['allp.py','prewalk.py']:
  subprocess.run(['python','-B',f],cwd=t,check=True)
