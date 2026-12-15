from kq716 import *
from kq710 import *
from kq575 import image
def rev(a,b,act,obs,supp=[]):
 v=[k for k in range(36)if k not in act]
 q,e=circuit(a,b,v);nin=len(e);V=[q[j] for j in obs]+[1<<36]+supp
 d=basis(V);ops=[];cons=[]
 def append(x):
    m=1<<len(V);V.append(x)
    while x and x.bit_length()-1 in d:
      z,f=d[x.bit_length()-1];x^=z;m^=f
    if x:d[x.bit_length()-1]=x,m
 while e:
    old=len(e)
    temp=[]
    for i,a0,b0,c in reversed(e):
       x=lookup(d,a0);y=lookup(d,b0)
       if x!=None and y!=None:
          w=lookup(d,c)
          ops.append((i,x,y,w))
          if w!=None:cons.append((len(ops),i,axes(w)))
          append(c)
       else:temp.append((i,a0,b0,c))
    e=temp[::-1]
    if old==len(e):break
 sol=[lookup(d,1<<k) if k not in v else 0 for k in range(36)]
 return ops,e,sol,cons
def info():
 qq={}
 for i,g,p,h,q,b in replay(sample(90),0,4554):
    if i in [844,1352,1410,1499,2782,2821,2902,3692,3921,4554]:
       qq[i]=[j for j,x in enumerate(q) if x]
 return qq
if __name__=='__main__':
 qq=info()
 for a,b,g in [(3921,4554,[5]),(2782,3921,[]),(1499,2782,[]),(1352,1499,[]),(1352,4554,[5]),(844,1352,[])]:
    obs=qq[b][:]; 
    if b==4554:obs.remove(23)
    ops,e,sol,cons=rev(a,b,qq[a],obs,[1<<k for k in g]);miss=[k for k,x in enumerate(sol) if x==None]
    print(a,b,len(ops),len(e),cons[:4],miss)
    if len(e)>0:
       fresh={x:(i,p)for i,l,r,c in e for p,x in enumerate([l,r])}
       for nn in range(7):
          V=qq[a];cands=[(len(rev(a,b,V,obs,[1<<t for t in g+[j]])[1]),j)for j in miss if j not in g]
          if not cands: break
          num,j=min(cands);g.append(j)
          ops,e,sol,cons=rev(a,b,V,obs,[1<<k for k in g]);miss=[k for k,x in enumerate(sol) if x==None]
          print('guess',g,'rest',num,'deps',[(i,t)for i,t,w in cons],'miss',miss)
          if not e:break

