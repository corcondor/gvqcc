"""Evaluate decisions before the second round of HMR. Original builder Syed Asad Ali."""
from cells import *
from fractions import Fraction
from itertools import product
X,g,K,F,q,cuts=grab(N)
W,r,y,p,s,a,c,e,A,G,j,flag=X
H=(W^G)&(p^s^a)
T=(c&(c^e)&(A^p))^(A&(W^y))
P=e&(A^c^s); U=P^c^A; V=((P^y^c^e)&(A^e^s))^A
u=U^(e&G); v=(A^e^s)&(u^G^s^y); z=s^G^u
assert F==(((e^U^V^y)&(e^s^r))^(y&V))
assert F==(((r^z)&(y^z^v))^((W^e^u)&(z^v)))
assert H==p^s^a^(flag&s&(W^p))
assert U==W^(s&p)^(a&p)^j^(p&j)^e^(e&s)^(e&j)^(H&j)^((p^j)&e&(p^H))
assert V==T^p^e^H^(y&s)^(y&e)^(p&s)^(p&a)^(s&U)^(U&H)
print('x',N,'different U,V',(u^U).bit_count(),(v^V).bit_count())
base=[W,r,y,p,s,a,j,flag,F,e]
def equation(B,t):
 names=['1','r','y','p','s','a','j','flag','F','e','U','kept']
 terms=[f'{names[i]}*{names[j]}' for i in range(len(B))for j in range(i,len(B))]+['T']
 code=solve(mat(quad(B)+[T])[0],t)
 if code==None:return None
 assert xorlist(quad(B)+[T],vec(code))==t
 return ' + '.join(terms[i]for i in vec(code))
for name,t0,k in [('G',G,1),('H',H,0)]:
 for n,(signal,target) in enumerate(((U,V),(u,v))):
  sol=equation(base+[signal,t0],target)
  print('retain',name,'arithmetic',n,'V:',sol)
  if n==k: assert sol!=None
# Two implemented schemes. For G the U' term needs H if b1778 is true.
# For H the b1384 or b1388 calculation would request G. If neither
# is true we can pay directly for the b2137 sign instead.
def price(retain,m):
 costs=[]
 for hmr_c,hmr_e,hmr_u,hmr_h in product(range(2),repeat=4):
  rebuild_H=hmr_c|hmr_e|hmr_u
  rebuild_G=m|hmr_e
  costs.append(rebuild_H if retain=='G' else (rebuild_G or hmr_h))
 return Fraction(sum(costs),len(costs))
options=[]
for policy in product('GH',repeat=2):
 cost=sum(price(k,m) for m,k in enumerate(policy))/2
 print(''.join(policy),'b1384 = 0, 1:',price(policy[0],0),price(policy[1],1),'mean',cost)
 options.append((cost,policy))
assert min(options)==(Fraction(13,16),('H','G'))
