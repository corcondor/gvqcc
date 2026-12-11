"""Apple-to-apple #671 phase-only test. Conjugate both sides of the Schur
solve by X -> X+a in char. 2, keeping the physical root scan unchanged.
Upstream Syed Asad Ali and corcondor/gvqcc #671. See NOTICE.
"""
from build_phase import *
import sys
def gate(words,a):
 ops=[];x=[];y=[];one=[]
 for loc,mono in [(list(range(35)),True),(words,False)]:
  k=a
  for shift in (1,2,4,8,16,32):
   for j in range(35):
    if j&shift:
     for i in range(12):
      m=mul(k,1<<i)
      while m:
       b=(m&-m).bit_length()-1;m&=m-1
       ops.append(33);x.append(12*loc[j]+i);y.append(12*loc[j^shift]+b)
   k=mul(k,k)
  # Add the affine part (X+a)^35 + X^35 after the triangular transform.
  if mono:
   for j in range(35):
    if (35&j)==j:
     k=EX[(LOG[a]*(35-j))%4095]
     for t in range(12):
      if k>>t&1:ops.append(17);one.append(12*loc[j]+t)
 return {j:np.asarray({1:ops,5:x,6:y,7:one}.get(j,[]),dtype='u1' if j==1 else '<u4') for j in range(1,10)}
def translate(src,out,a,raw):
 assert sha(src)==DIRECT_SHA
 q,b,regs,s=read(src)
 front,end=2610480,25728575
 def cut(i,j):
  t={1:s[1][i:j]}
  for k in range(2,10):
   lo=np.count_nonzero(selection(s,k)[:i]);hi=np.count_nonzero(selection(s,k)[:j])
   t[k]=s[k][lo:hi]
  return t
 scan=cut(front,end)
 if raw:scan,_=change_scan(scan,mask_rows())
 before=gate(list(range(35,70)),a)
 after=gate([69]+[r for i in range(67,34,-2) for r in (i,i+1)],a)
 parts=[before,cut(0,front),after,scan,after,cut(end,len(s[1])),before]
 sizes=[sum(len(part[k]) for part in parts) for k in range(1,10)]
 assert sum(np.count_nonzero((part[1]>>4&3)==3) for part in parts)==190871
 with open(out,'wb') as f:
  f.write(MAGIC+struct.pack('<4I',2,q,b,len(regs))+struct.pack('<9Q',sizes[0],190871,sizes[4],sizes[6],sizes[7],sizes[8],0,0,0))
  for r in regs:f.write(struct.pack('<2Q',0,len(r))+r)
  for k in range(1,10):
   f.write(struct.pack('<2Q',k,sizes[k-1]*(1 if k==1 else 4)))
   for part in parts:part[k].tofile(f)
  f.write(struct.pack('<5Q',10,0,11,8,0))
 rec=dict(sha256=sha(out),parent=sha(src),Q=q,ops=sizes[0],paid=190871,shift=a,raw_numerator=raw,added_X=2*(len(before[7])+len(after[7])),added_CX=2*(len(before[5])+len(after[5])))
 print(rec);out.with_suffix('.json').write_text(json.dumps(rec,indent=2))
if __name__=='__main__':translate(P(sys.argv[1]),P(sys.argv[2]),int(sys.argv[3]),bool(int(sys.argv[4])))
