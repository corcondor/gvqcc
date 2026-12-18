import json,itertools
globals().update(json.load(open('cache.json','r')))
def ev(m,v):
 s=0
 for i,u in enumerate(v):
  if m>>i&1:s^=u
 return s
def reduction(s):
 b={};ker=[]
 for i,v in enumerate(s):
  m=1<<i
  while v:
   j=v.bit_length()
   if j in b:
    x,y=b[j];v^=x;m^=y
   else:b[j]=v,m;break
  if not v:ker.append(m)
 return b,ker
def rank(s):return len(reduction(s)[0])
def solve(b,v):
 m=0
 while v:
  j=v.bit_length()
  if j not in b:return
  x,y=b[j];v^=x;m^=y
 return m
def quad(s):return [x&y for x,y in itertools.combinations_with_replacement(s,2)]
if __name__=='__main__':
 for m in range(32):
  print(format(m,'05b')[::-1],[(y&7)+((y>>1)&8) for t in range(2)for k,y,c in truth if k==m+32*t],[(y&7)+((y>>1)&8) for t in range(2)for k,y,c in truth if k==m+32*t+64])
 for i in range(7):
  print(i,'in F',solve(reduction(F)[0],X0[i+1])!=None)
 print('sg',[(i,solve(reduction(F)[0],s)!=None)for i,s in sg.items()])
 print('rank',rank(X0),rank(quad(X0)),rank(F+quad(X0)),rank(F+quad(X)))
