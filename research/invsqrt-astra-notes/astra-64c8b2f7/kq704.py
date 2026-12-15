from kq485 import *
def circuit(start=4638,end=6364,ignored=[21,27]):
 q=[(1<<k) if k not in ignored else 0 for k in range(36)];e=[];u=37
 for i,g,p,h,_,b in replay([1],0,end):
   if i<start or not h:continue
   if i>=end:break
   if g=='X':q[p[0]]^=1<<36
   if g=='CX':q[p[1]]^=q[p[0]]
   if g=='CCX':
      e.append((i,q[p[0]],q[p[1]],1<<u));q[p[2]]^=1<<u;u+=1
   if g=='HMR':q[p[0]]=0
 return q,e
def close(start=4638,end=6364,ignored=[21,27],guesses=[]):
 q,e=circuit(start,end,ignored)
 V=q+[1<<36]+guesses
 d=basis(V);ops=[]
 def append(x):
    m=1<<len(V);V.append(x)
    while x and x.bit_length()-1 in d:
      z,f=d[x.bit_length()-1];x^=z;m^=f
    if x:d[x.bit_length()-1]=x,m
 while e:
    old=len(e)
    temp=[]
    for i,a,b,c in reversed(e):
       x=lookup(d,a);y=lookup(d,b)
       if x!=None and y!=None:
         ops.append((i,x,y));append(c)
       else:temp.append((i,a,b,c))
    e=temp[::-1]
    if old==len(e):break
 sol=[lookup(d,1<<k)if k not in ignored else 0 for k in range(36)]
 return ops,e,sol,d
if __name__=='__main__':
 for a,b in [(4638,6364),(4638,4692),(4638,4699),(4699,4721),(4721,4793),(4817,4888),(4888,4960),(6065,6129),(6129,6197),(6197,6256),(6256,6306),(6306,6364)]:
   o,e,r,d=close(a,b)
   print('range',a,b,'solved',len(o),'unresolved',len(e),[z[0]for z in e[-10:]],'missing',[k for k,x in enumerate(r)if x==None])
   if e and len(e)<20:print('unresolved',[(i,axes(x),axes(y),lookup(d,x)!=None,lookup(d,y)!=None)for i,x,y,z in e])

