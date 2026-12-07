"""Symbolic independent-coin audit on all 4096 GF(4096) inputs."""
from whole_debt import newtpl
import json
N=4096; allbits=(1<<N)-1
pack=lambda a:[sum(((x>>j)&1)<<i for i,x in enumerate(a)) for j in range(12)]
def mul(a,b):
 r=0
 while b:
  if b&1:r^=a
  a<<=1
  if a&4096:a^=0x1053
  b>>=1
 return r
def inverse(x):
 y=1;n=4094
 while n:
  if n&1:y=mul(y,x)
  x=mul(x,x);n>>=1
 return y
init=pack(range(N)); q=init+[0]*24;c={};coeff=[]
def run(t):
 for op,a,b,d,m,k in t.g:
  if op==17:q[a]^=allbits
  elif op==33:q[b]^=q[a]
  elif op==34:q[a],q[b]=q[b],q[a]
  elif op==49:q[d]^=q[a]&q[b]
  elif op==80:c[m]=len(coeff);coeff.append(q[a]);q[a]=0
  elif op==144:coeff[c[k]]^=q[a]
  elif op==160:coeff[c[k]]^=q[a]&q[b]
  elif op==64:c.pop(m,None)
  else:raise ValueError(op)
run(newtpl(('IF',)))
assert q==pack([inverse(x) for x in range(N)])+[0]*24
assert set(c)==set(range(12))
assert not any(v for i,v in enumerate(coeff) if i not in c.values())
forward_events=len(coeff)
run(newtpl(('IR',)))
assert q==init+[0]*24 and not c and not any(coeff)
print(json.dumps(dict(input_words=N,forward_events=forward_events,pair_independent_HMR_events=len(coeff),phase_coefficients_checked=len(coeff)*N,value_errors=0,scratch_errors=0,phase_coefficient_errors=0,scope='inversion pair, not whole oracle')))
