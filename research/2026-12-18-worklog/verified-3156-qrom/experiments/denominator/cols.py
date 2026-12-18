from db import *
U=(1<<32)-1
inputs=[U]+[sum((i>>j&1)<<i for i in range(32))for j in range(5)]
H=[sum(((w>>i)&1)<<int(format(i,'05b')[::-1],2) for i in range(32)) for w in high]
def compact(f):
 res=0;good=0
 for i in range(383):
  k=1<<((z[i]>>7)&31)
  if good&k and bool(res&k)!=bool(f>>i&1):return
  if f>>i&1:res|=k
  good|=k
 assert good==U
 return res
def lift(f):return sum(((f>>((z[i]>>7)&31))&1)<<i for i in range(383))
def mapping(f,g):
 a0=a1=g0=g1=0
 for i in range(383):
  k=1<<((z[i]>>7)&31)
  if f>>i&1:
   if g1&k:assert bool(a1&k)==bool(g>>i&1)
   g1|=k
   if g>>i&1:a1|=k
  else:
   if g0&k:assert bool(a0&k)==bool(g>>i&1)
   g0|=k
   if g>>i&1:a0|=k
 assert g0|g1==U
 return a0,a1,g0,g1
def fib(f,g):
 a,b,u,v=mapping(f,g)
 return a,a^b,u&v,U^u
if __name__=='__main__':
 print('u',len(H))
 print('YZ',fib(X[6]^X[7], X[14]^(X[6]&X[7])))
 print('AB',fib(X[14], X[15]))
 for m in range(1,4):
  try:print('CD',m,fib(ev(m,X[14:16]),X[16]))
  except:pass
