"""Check the terminal cleanup and extract explicit free phase masks for all rows."""
from itertools import combinations_with_replacement
import sys
X=[sum(((i>>j)&1)<<i for i in range(64))for j in range(6)]
O=(1<<64)-1
def xor(v,r):
 u=0
 for i,a in enumerate(v):
  if r>>i&1:u^=a
 return u
def quad(t,D):
 keys=list(combinations_with_replacement(D,2))
 v=[D[i]&D[j] for i,j in keys]
 mat={}
 for i,x in enumerate(v):
  r=1<<i
  while x and (j:=x.bit_length()) in mat:
   w,m=mat[j];x^=w;r^=m
  if x:mat[x.bit_length()]=(x,r)
 y=t;mask=0
 while y:
  w,m=mat[y.bit_length()];y^=w;mask^=m
 assert xor(v,mask)==t
 return ' '.join(a if a==b else b if a=='1' else a+b for i,(a,b) in enumerate(keys) if mask>>i&1)
def verify(row):
 i,j,r,s,a,b,c,*_=map(int,row.split(' T ')[0].split())
 m=xor(X+[a],i)&xor(X+[a],j)
 n=xor(X+[a,m],r)&xor(X+[a,m],s)
 D={'1':O,**{f'x{k}':v for k,v in enumerate(X)}}
 try:
  clear_a=quad(a,D)
 except KeyError:
  print('a',quad(a,dict(D,m=m)))
  print('m',quad(m,D))
  print('c',quad(c,dict(D,a=a,b=b)))
 else:
  print('a',clear_a)
  print('m',quad(m,dict(D,a=a)))
  print('c',quad(c,dict(D,b=b,a=a,m=m)))
 D['a']=a
 D['m']=m
 print('n',quad(n,D))
 print('b',quad(b,dict(D,n=n)))
if __name__=='__main__':
 for row in sys.stdin:verify(row)
