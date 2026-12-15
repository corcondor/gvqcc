from kq717 import *
import kq622 as t
from kq575 import image
ev,X=events()
def signature(a,b):
  ss=image(b,a)
  d=basis(ss)
  t.active=sorted(d.keys())
  print(a,b,'vars',len(d),'axes',t.active, 'miss axes',[x for x in active if x not in d])
  cs=constraints([l for l in ev if a<=l[0]<b])
  nn=0;pc=0
  for i,g,p in ev:
     if not a<=i<b:continue
     if g=='CCX':nn+=1
     if i in cs:
        u,z=cs[i];print(i,nn-pc,axes(u),axes(z));pc=nn
if __name__=='__main__':
 for a,b in [(1352,2807),(2807,3921),(3921,4554),(1352,3921)]:
   signature(a,b)

