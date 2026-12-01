"""Reproduce two 35-wire local replacements in the exact c04bf1d0 tape.
Derived research only: the full tape stays 36Q, paid unchanged.
See upstream NOTICE in r3262_mizero36/rebuild.py.
"""
import sys, struct, hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'r3262_mizero36'))
import rebuild as R
PARENT='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
TARGET='9fdad528bffcaa0d23a0c860c326fe555faa8f682048f56f48bc898979ae74d4'
# Physical ops; all local replacements preserve the absent q22 or q35.
P1=[[33,4,6],[33,4,8],[33,4,32],[33,4,35],[33,32,6],[49,23,6,4],[33,32,6],[33,4,35],[33,4,32],[33,4,8],[33,4,6],[33,35,8],[33,35,6],[33,35,4],[33,33,35],[33,33,32],[33,32,4],[34,32,35],[33,30,23],[33,29,23],[33,27,23],[33,26,23],[33,24,23],[33,21,35],[33,21,32],[33,21,8],[33,18,35],[33,18,32],[33,18,8],[33,16,35],[33,16,32],[33,16,8],[33,16,6],[33,14,35],[33,14,32],[33,14,8],[33,14,6],[33,13,4],[33,10,35],[33,10,32],[33,10,8],[33,10,6],[33,10,4],[33,8,35],[33,8,32],[33,8,4],[33,8,0],[33,6,35],[33,6,4],[34,6,8],[33,4,35],[33,4,32],[34,4,6],[33,0,35],[33,0,32],[33,0,8],[33,0,6],[33,0,4]]
P2=[[49,13,34,14],[33,34,14],[33,13,14]]
def decode(data):
 # Parent decoder expects the upstream 2124 bit header; exact Mizero uses 2125.
 h=list(R.H.unpack_from(data,16));assert h[:4]==[2,36,2125,1]
 h[2]=2124
 fake=data[:16]+R.H.pack(*h)+data[104:]
 h,sec,ops=R.decode(fake);h[2]=2125
 return h,sec,ops
def build(data):
 assert R.sha(data)==PARENT
 h,sec,ops=decode(data)
 assert R.encode(data,h.copy(),sec,ops)==data
 assert ops[318]==(49,(23,32,22),None,None)
 assert ops[377]==(80,(22,),9,None)
 assert ops[1683]==(49,(13,34,35),None,None)
 assert ops[1689]==(80,(35,),1665,None)
 for a,b,k in [(377,389,9),(1689,1690,1665)]:
  assert all(o[3]==k and (o[0]&127) in (16,32) for o in ops[a+1:b+1])
  assert all(a<=i<=b for i,o in enumerate(ops) if o[2]==k or o[3]==k)
 def expand(p):return [(o[0],tuple(o[1:]),None,None)for o in p]
 assert all(22 not in p[1:] for p in P1)
 assert all(35 not in p[1:] for p in P2)
 new=ops[:318]+expand(P1)+ops[390:1683]+expand(P2)+ops[1691:]
 assert len(new)==35452
 result=R.encode(data,h,sec,new)
 assert R.sha(result)==TARGET
 return result
if __name__=='__main__':
 data=R.build(R.merge.donor())
 out=Path(sys.argv[1]);out.write_bytes(build(data))
 Path('NOTICE.txt').write_text(R.NOTICE)
 print(TARGET)
