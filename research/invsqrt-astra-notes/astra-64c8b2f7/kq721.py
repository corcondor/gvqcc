from kq719 import *
from kq718 import ev
A=[8,20,12,33,10,5,6,11,2,19,4,3,0,32,22,31,25,29]
def chunks(a=2807,b=3921,targets=A):
    d=[];q=[1<<j for j in range(36)];op=[]
    for i,g,p in ev:
      if not a<=i<b:continue
      if g=="CX":q[p[1]]^=q[p[0]]
      if g=="SWAP":q[p[0]],q[p[1]]=q[p[1]],q[p[0]]
      if g=="HMR":q[p[0]]=0
      if g=="CCX":
          op.append((i,q[p[0]],q[p[1]]));q[p[2]]^=1<<(35+len(op))
          if p[2]==targets[len(d)]:
             d.append((targets[len(d)],op,q))
             if len(d)==len(targets):break
             q=[1<<j for j in range(36)];op=[]
    return d
if __name__=='__main__':
 for t,op,q in chunks():
    print(t,op[-1][0],len(op),hex(q[t]>>36),[(x>>36,y>>36) for i,x,y in op])

