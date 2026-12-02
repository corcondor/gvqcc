"""Exact reset-fiber construction using the public #622 weights.
Arbitrary boundary inputs; not a reachable-syndrome lower bound."""
from pathlib import Path
import json,random
W=[[2650,2565,2650],[226,191,226],[3876,1305,3876],[4010,3256,4010],[2347,2500,2347],[1104,1053,1104],[102,3065,102],[1358,3568,1358],[1535,3207,1535],[3525,2155,3525],[1544,804,1544],[1521,2704,1521],[1,1139,1],[1038,1756,1038],[1550,3877,1550],[3215,1049,3215],[2308,3015,2308],[74,1010,74],[1421,632,1421],[3536,1997,3536],[1463,1235,1463],[3772,3676,3772],[1971,1010,1971],[2974,1404,2974],[3350,2036,3350],[334,3303,334],[2819,792,2819]]
def gf(a,b):
 z=0
 while b:
  if b&1:z^=a
  b>>=1;a<<=1
  if a&4096:a^=4179
 return z
E=[1]
for _ in range(4094):E.append(gf(E[-1],2))
assert len(set(E))==4095
L=[0]*4096
for i,a in enumerate(E):L[a]=i
E*=2
def mul(a,b):return E[L[a]+L[b]] if a and b else 0
def inv(a):assert a;return E[4095-L[a]]
def trim(a):
 while len(a)>1 and a[-1]==0:a.pop()
 return a
def add(a,b):return trim([(a[i] if i<len(a) else 0)^(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])
def scale(a,c):return trim([mul(x,c) for x in a])
def pmul(a,b):
 z=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]^=mul(x,y)
 return trim(z)
def peval(a,x):
 z=0
 for q in reversed(a):z=mul(z,x)^q
 return z
def transfer(A,W,p=[1],q=[0]):
 for a,w in zip(A,W):p,q=add(pmul(a,p),pmul(w,q)),p
 return p,q
def params(weights,betas):
 ws=weights[::2];H=[scale(w,inv(w[-1])) for w in ws];m=len(H)
 assert len(set(map(tuple,H)))==m
 assert all(H[i]==scale(weights[2*i+1],inv(weights[2*i+1][-1])) for i in range(m))
 uv=[];i=j=0
 if m%2:uv.append(([0],betas[0]));i=j=1
 while i<m:
  uv.extend([([1],add(H[i],H[i+1])),([1],betas[j])]);i+=2;j+=1
 assert j==len(betas)
 c=1;A=[]
 for i,(u,beta) in enumerate(uv):
  w=ws[i];v=scale(u,w[-1]);lam=mul(weights[2*i+1][-1],inv(w[-1]));cn=mul(c,lam)
  A.extend([scale(v,inv(c)),scale(beta,cn)]);c=cn
 return A,H
def pack(a,b,k):return sum(x<<(12*i) for i,x in enumerate(a))^(sum(x<<(12*i) for i,x in enumerate(b))<<(12*(k+2)))
def binrank(cs):
 piv={}
 for v in cs:
  while v:
   i=v.bit_length()-1
   if i in piv:v^=piv[i]
   else:piv[i]=v;break
 return len(piv)
def test(s,k,rng):
 ws=W[s-1:s-1+k];n=(k//2+1)//2
 zeros=[[0,0] for _ in range(n)]
 A,H=params(ws,zeros)
 first=transfer(A,ws);base=pack(*transfer(A,ws,[0],[1]),k)
 cols=[]
 for j in range(n):
  for b in range(24):
   x=[[0,0] for _ in range(n)];x[j][b//12]=1<<(b%12)
   a,_=params(ws,x);assert transfer(a,ws)==first
   cols.append(pack(*transfer(a,ws,[0],[1]),k)^base)
 rank=binrank(cols);assert rank==24*n,(s,k,rank)
 for trial in range(16):
  x=[[rng.randrange(4096),rng.randrange(4096)] for _ in range(n)];a,_=params(ws,x);assert transfer(a,ws)==first
  expected=base
  for j in range(n):
   for b in range(24):
    if x[j][b//12]>>(b%12)&1:expected^=cols[24*j+b]
  assert pack(*transfer(a,ws,[0],[1]),k)==expected
 return {'start':s,'length':k,'rank':rank,'free_parameters':n,'first_column':first}
if __name__=='__main__':
 assert all(peval(w,x) for w in W for x in range(4096))
 rng=random.Random(20261203);rows=[]
 for s in range(2,28,2):
  for k in range(2,29-s,2):rows.append(test(s,k,rng))
 print('aligned even windows',len(rows),'random affine tests',len(rows)*16,'basis columns',sum(r['rank'] for r in rows))
 for r in rows:
  if r['start']+r['length']==28:print('terminal',r['length'],'rank',r['rank'])
 Path('fiber_receipt.json').write_text(json.dumps(rows,indent=2)+'\n')
