from fractions import Fraction as F
from functools import cache
@cache
def dp(n,started,role,reward,right):
 if n==0:return 0,0,0
 early=dp(n-1,started,0,reward,right)
 m,a,c=dp(n-1,True,2 if role==1 else 1,reward,right)
 take=m+1,a+(not started),c+(role==2)
 score=lambda r:(r[1]-2*r[2]+reward*r[0],r[0]*right)
 yes=min(early,take,key=score)
 return tuple(F(x+y)/2 for x,y in zip(early,yes))
def solve(n,target):
 left=dp(n,False,0,100,1);right=dp(n,False,0,-100,1)
 while True:
  rat=lambda x:x[1]-2*x[2]
  r=F(rat(right)-rat(left),left[0]-right[0])
  a,b=[dp(n,False,0,r,i) for i in [1,-1]]
  if target<a[0]:right=a
  elif target>b[0]:left=b
  else:
   print('reward',r,'lower',a,'upper',b)
   z=rat(a)-(target-a[0])*r
   return 6*target+z
if __name__=='__main__':
 for m in [F(1297,256),F(2597,512)]:
  t=solve(12,m)
  print('m',m,'added T',t,float(t),'fee increment',float((t-4*m)*9))
