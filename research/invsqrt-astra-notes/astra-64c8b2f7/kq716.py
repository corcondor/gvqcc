from kq485 import *
def circuit(start=4638,end=6364,ignored=[21,27]):
 q=[(1<<k) if k not in ignored else 0 for k in range(36)];e=[];u=37
 for i,g,p,h,_,b in replay([1],0,end):
   if i<start or not h:continue
   if i>=end:break
   if g=='X':q[p[0]]^=1<<36
   if g=='CX':q[p[1]]^=q[p[0]]
   if g=='SWAP':q[p[0]],q[p[1]]=q[p[1]],q[p[0]]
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
from kq622 import active
from kq581Build import linear
if __name__=="__main__":
 for a,v in [(3921,[7,9,21,23,24,27]),(4111,[7,9,23,24]),(4325,[7,9,23]),(4401,[7,9,21,23,27]),(2782,[7,9,24]),(1499,[7,9,21,23,24,25,27,29])]:
  q0,e0=circuit(a,4554,v);q0[23]=0
  def rank(g):
    e=e0;V=q0+[1<<36]+g
    while True:
       d=basis(V);left=[]
       for i,x,y,z in e:
          if lookup(d,x)!=None and lookup(d,y)!=None: V.append(z)
          else:left.append((i,x,y,z))
       if len(e)==len(left):return e,d,[k for k in range(36)if k not in v and lookup(d,1<<k)==None]
       e=left
  g=[]
  while len(g)<=6:
    e,d,m=rank(g)
    if not e:break
    opts={1<<k:('input',k)for k in m}
    for i,x,y,z in e:
      if lookup(d,x)==None:opts[x]=('L',i)
      if lookup(d,y)==None:opts[y]=('R',i)
    best=min(opts,key=lambda x:len(rank(g+[x])[0]));g.append(best)
    print(a,len(e),opts[best],len(m),flush=True)
    if len(e)>175:break
  print('sol',a,len(g),'rest',len(e),m,flush=True)
 
