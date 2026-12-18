from cols import *
from itertools import product
# For every high x and controls a, b, compare sets of (W, desired output).
checked=0
for x in range(32):
 domain=[(i>>5&1,i>>6&1,y&23)for i,y,n in truth if i&31==x]
 def image(a,b):return {((t^a)&(n^b),y)for t,n,y in domain}
 for a,b in product(range(2),repeat=2):
  old=image(a,b)
  # A decoder using no direct t,n cannot be correct on a conflicting fiber.
  if len(old)>len({w for w,y in old}):continue
  assert image(b,b)<=old,(x,a,b,old,image(b,b))
  checked+=1
print('feasible fibers checked',checked)
