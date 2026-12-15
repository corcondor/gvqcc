from kq559 import *
from kq581Build import linear
import json
xx=list(range(4,16));M=4095
active=[j for j in range(36)if j not in (7,9,13,17,21,23,27,28,30)]
def events():
 ev=[]
 for i,g,p,h,q,b in replay(xx,0,4554):
    if i<844 or not h:continue
    if i==844:X=q[:]
    if i==4554:break
    if g in ('CCX','CX','HMR','X','SWAP'):
      ev.append((i,g,p))
 return ev,X
def constraints(ev):
 t=[1<<j if j in active else 0 for j in range(36)]
 rows=[];sigs=[];forms=[]
 for i,g,p in reversed(ev):
    if g=='CX':t[p[0]]^=t[p[1]]
    if g=='HMR':t[p[0]]=0
    if g=='SWAP':t[p[0]],t[p[1]]=t[p[1]],t[p[0]]
    if g!='CCX':continue
    v=t[p[2]]
    if not v or lookup(basis(rows),v)!=None:continue
    cols=[sum((r>>j&1)<<k for k,r in enumerate(rows))for j in active]
    ks=linear(cols,0)[1];u=next(sum(1<<active[j]for j in sl(h))for h in ks if (sum(1<<active[j]for j in sl(h))&v).bit_count()&1)
    assert all((a&u).bit_count()%2==0 for a in rows)
    z=sum(((x&u).bit_count()&1)<<j for j,x in enumerate(t))
    rows.append(v);sigs.append((i,u,z))
 assert len(rows)==len(active),(len(rows),len(active))
 return dict((i,(u,z))for i,u,z in reversed(sigs))
