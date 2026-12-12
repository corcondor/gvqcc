# Solve *variable fanout* on existing nonlinear products, not just deletions.
exec(open('joint.py').read().split('# A variable')[0])
import itertools,random,collections
def null(rows,nv):
 B={}
 for v in rows:
  if v:basis_add(B,v)
 piv=set(B);res=[]
 for f in range(nv):
  if f in piv:continue
  v=1<<f
  for k in sorted(piv):
   if (B[k][0]&v).bit_count()%2:v^=1<<k
  res.append(v)
 return res
def orth(vs,nv):return null(vs,nv)
# Conservative independently safe physical directions at each terminal CCX;
# CNOT conjugation realizes any linear combination of these at unit CCX.
def spans(rows,good):
 v=[1<<(35+i) for i in range(11)]+[1<<i for i in range(35)]+[1<<(46+i) for i in range(82)]
 S={}
 for i in reversed(range(len(rows))):
  o,ws,m,c,a=rows[i];k=o&127
  if k==49:
   x,y,t=ws
   if i in good:
    B={}
    for j,z in enumerate(v):
     if j not in (x,y) and z is not None and 0<z<(1<<35):basis_add(B,z,1<<j)
    S[i]=B
   v[x]=v[y]=None
  elif k==33:
   x,y=ws;v[x]=None if v[x] is None or v[y] is None else v[x]^v[y]
  elif k==34:
   x,y=ws;v[x],v[y]=v[y],v[x]
  elif k==80:v[ws[0]]=None
  elif k in (16,32,48):
   for a in ws:v[a]=None
 return S
D=[]; allsp={}
for k,(_,_,rows,B,L) in enumerate(banks):
 ds=[(i,v,f) for bk,i,v,f,c in deletes if bk==k]
 sp=spans(rows,{i for i,v,f in ds});allsp.update({(k,i):B for i,B in sp.items()})
 a=[(-1-j,0,F if not j else bit((ar>>(j-1))&1)) for j in range(12)]
 D.append(a+ds)
 print('directions',k,min(map(len,sp.values())),max(map(len,sp.val¶»§q«^