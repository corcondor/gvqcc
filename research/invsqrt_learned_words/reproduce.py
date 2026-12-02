# SPDX-License-Identifier: Apache-2.0
# Original builder Syed Asad Ali; maoxin123, Elias T.-H. Shieh/team, Mizero Lucky Gall.
# Complete register-level carry-chain reconstruction from exact #608 source.
import sys,json,collections,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'r3262_maoxin36'))
from build_deferred import read,write,sha
PARENT='85fbda03a5b4eb56ee4bf1f918211f9b8f04538b804757d5c6c00bdc44bf6ce3'
PINS={'word_majority':'6876c69ac55e61fb78221e48178f394f1bf30356f0efbb05d2ebe2ef40eff16a','word_carry_gauge':'02bf90f5b7662d302bc5852a8d56e2790555b54ef5fb684fe1d5390d0c968fee'}
def op(k,*q,b=None,c=None):return k|(128 if c is not None else 0),q,b,c,None
def match(r,i):
 p=r[i:i+9]
 if [v[0] for v in p]!=[33,33,49,33,33,33,33,33,80]:return
 c,a=p[0][1];c2,b=p[1][1];a2,b2,d=p[2][1]
 if len({a,b,c,d})!=4 or c2!=c or (a2,b2)!=(a,b):return
 if [v[1] for v in p[3:]]!=[(c,b),(c,a),(c,d),(a,b),(c,b),(c,)]:return
 if any(v[3] is not None for v in p):return
 return a,b,c,d,p[-1][2]
def extract(r):
 depth=0;ms={}
 for i,x in enumerate(r):
  if depth==0 and (m:=match(r,i)):ms[i]=m
  if x[0]==129:depth+=1
  elif x[0]==1:depth-=1
 assert depth==0
 out=[]
 for i,m in ms.items():
  if i-9 in ms and ms[i-9][3]==m[2]:continue
  j=i;cc=[]
  while j in ms and (not cc or cc[-1][3]==ms[j][2]):cc.append(ms[j]);j+=9
  out.append((i,j,cc))
 assert len(out)==65 and sum(len(c) for _,_,c in out)==len(ms)==328
 return out
def majority(cc):
 rr=[]
 for a,b,c,d,m in cc:
  rr.extend([op(33,a,b),op(33,a,c),op(49,b,c,d),op(33,a,d),op(33,a,c),op(33,c,b),op(80,c,b=m)])
 return rr
def gauge(cc):
 rr=[]
 for j,(a,b,c,d,m) in enumerate(cc):
  if j==0:rr.append(op(33,a,c))
  rr.extend([op(33,a,b),op(49,b,c,d),op(33,a,d),op(33,c,b),op(33,a,b)])
  if j+1<len(cc):
   a2,b2,c2,d2,m2=cc[j+1];assert c2==d and a2 not in (a,b,c,d)
   rr.append(op(33,a2,d))
  rr.extend([op(80,c,b=m),op(16,a,c=m)])
 return rr
def replay(rows,q0,bits):
 q=q0[:];phase=0;bb={};seen=[]
 for o,w,m,c,a in rows:
  k=o&127;g=1 if c is None else bb[c]
  if k==33:q[w[1]]^=g&q[w[0]]
  elif k==49:q[w[2]]^=g&q[w[0]]&q[w[1]]
  elif k==80:bb[m]=bits[m];phase^=q[w[0]]&bb[m];q[w[0]]=0;seen.append(m)
  elif k==16:phase^=g&q[w[0]]
  else:raise ValueError(o)
 return q,bb,phase,seen
def main():
 raw=Path(sys.argv[1]).read_bytes();assert sha(raw)==PARENT;h,regs,r=read(raw);assert len(r)==35340 and h[2]==36
 cs=extract(r);rg=__import__('random').Random(20261202)
 for lo,hi,cc in cs:
  for _ in range(256):
   q=[rg.randrange(2) for _ in range(36)];bb={m:rg.randrange(2) for *_,m in cc};p=replay(r[lo:hi],q,bb)
   assert p==replay(majority(cc),q,bb)==replay(gauge(cc),q,bb)
 rec=[]
 for name,fn in [('word_majority',majority),('word_carry_gauge',gauge)]:
  rr=[];at=0
  for lo,hi,cc in cs:rr.extend(r[at:lo]);rr.extend(fn(cc));at=hi
  rr.extend(r[at:]);data=write(h,regs,rr);assert sha(data)==PINS[name];assert read(data)[2]==rr
  Path(name+'.kmb').write_bytes(data)
  co=collections.Counter(o&127 for o,*_ in rr)
  rec.append(dict(candidate=name,sha256=sha(data),ops=len(rr),paid=co[49]+co[48]+co[50],ccx=co[49],hmr=co[80],cx=co[33],q=h[2],word_checks=65*256))
 print(json.dumps(rec,indent=2));Path('word_repro.json').write_text(json.dumps(rec,indent=2))
if __name__=='__main__':main()
