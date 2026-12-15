from kq704 import *
from kq702 import q as qf,events
def branches():
 pp=[1,14,15,18,7,34];out=[1,21,27,7,34];ids={i:[]for i in range(32)}
 for j in range(64):
   q=[0]*36
   for k,z in enumerate(pp):q[z]=(j>>k)&1
   for i,g,p,h,_,b in replay([1],0,6413):
      if i<6364 or not h:continue
      if g=='X':q[p[0]]^=1
      if g=='CX':q[p[1]]^=q[p[0]]
      if g=='CCX':q[p[2]]^=q[p[0]]&q[p[1]]
      if g=='HMR':q[p[0]]=0
   w=sum(q[z]<<k for k,z in enumerate(out));ids[w].append(j&15)
   assert j>>4==w>>3
 return ids
def clean():
 cuts=[4638];d={21,27}
 for i,g,p,h,_,b in replay([1],0,6364):
   if i<4638 or not h:continue
   if g in ('CCX','X','CX'):d.discard(p[-1])
   if g=='HMR' and p[0]in(21,27):
      d.add(p[0])
      if len(d)==2:cuts.append(i+1)
 cuts.append(6364)
 return cuts
if __name__=='__main__':
 print(branches());cuts=clean();print(cuts)
 t=0
 for a,b in zip(cuts,cuts[1:]):
   o,e,r,d=close(a,b)
   assert not e,(a,b,e)
   t+=sum(x.bit_count()+y.bit_count()for i,x,y in o)+sum(x.bit_count()-1 for j,x in enumerate(r)if x!=1<<j)
 print('weight',t)

