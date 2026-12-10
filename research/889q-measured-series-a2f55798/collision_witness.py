"""Explicit obstruction: two weight-19 inputs with equal 37 filtered moments."""
import json
from functools import reduce
from operator import xor
def mul(a,b):
 c=0
 while b:
  if b&1:c^=a
  b>>=1;a<<=1
  if a&4096:a^=0x1053
 return c
def pw(a,n):
 y=1
 while n:
  if n&1:y=mul(y,a)
  n>>=1;a=mul(a,a)
 return y
def product(xs):return reduce(mul,xs,1)
def sm(xs):return reduce(xor,xs,0)
erase=[pw(2,i) for i in range(33)]
xs=[pw(2,i) for i in range(33,71)]
assert len(set(erase+xs))==71
E=lambda x:product(x^y for y in erase)
weights=[pw(mul(mul(x,E(x)),product(x^y for y in xs if y!=x)),4094) for x in xs]
assert all(weights)
A=list(zip(xs[:19],weights[:19]));B=list(zip(xs[19:],weights[19:]))
raw=lambda pairs:[sm(mul(e,pw(x,k)) for x,e in pairs) for k in range(1,71)]
filt=lambda pairs:[sm(mul(mul(e,E(x)),pw(x,k)) for x,e in pairs) for k in range(1,38)]
assert filt(A)==filt(B) and raw(A)!=raw(B)
bit=(weights[0]&-weights[0]).bit_length()-1
print(json.dumps(dict(weight=19,amplitudes_A=weights[:19],amplitudes_B=weights[19:],raw_S_A=raw(A),raw_S_B=raw(B),filtered=filt(A),mask_position=33,mask_bit=bit,phase_A=1,phase_B=0),indent=2))
