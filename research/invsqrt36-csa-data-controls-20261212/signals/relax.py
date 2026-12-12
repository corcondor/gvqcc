from focus import *
def indicators(q,C):
 vals=[]
 # data span complement in natural order
 Q=basis(C+q)[0]
 inds1=sorted(m.bit_length()-1-len(C)for v,m in Q.values()if m.bit_length()>len(C))
 assert len(inds1)==21
 U=[q[a] for a in inds1]
 for j,c in enumerate(C):
  mask=c&-c
  K=[((t&c)^(c if t&mask else 0))for t in U]
  D,H=basis(K)
  vals.append((K,len(H)))
  if j==10:
   full=[c]+K+[x&y for i,x in enumerate(K)for y in K[:i]]
   assert len(basis(full)[0])==232
 return vals
def relax(t,I,Q,C,k):
 a,b,d=map(lambda s:int(s[1:]),t[I[k]].split()[1:]);q=Q[k];D=q[b]^q[d]
 control=sum(((q[a]&c)==c)<<i for i,c in enumerate(C));control^=(2047 if control&1024 else 0)
 rows=indicators(q,C)
 classes=[]
 for j,c in enumerate(C):
  val=D&c
  z=val^(c if val&(-c) else 0)
  classes.append((z,rows[j][0]))
 active=sum(1<<i for i,(v,K)in enumerate(classes)if v)&1023
 used=control&active
 O=[]
 for h in range(1,1024):
  if used&~h:continue
  L=[sum(K[i]for j,(v,K)in enumerate(classes)if h>>j&1)for i in range(21)]
  if not rem(basis(L)[0],sum(v for j,(v,K) in enumerate(classes)if used>>j&1)):O.append(h)
 standard=[h for h in range(1,1024) if (h&active)==used]
 return active,used,O,standard
def check(name):
 t,I,Q,C=cuts(name)
 print(name)
 P=[]
 for k in range(1,29):
  act,need,Y,T=relax(t,I,Q,C,k)
  print(k,I[k],act,need,len(Y),len(T),Y[:12])
  P.append(Y)
if __name__=='__main__':check('double36')
def norm(v):return v^2047 if v&1024 else v
def canon(Y):
 A=basis(Y)[0]
 return tuple(rem({l:v for l,v in A.items()if l<j},A[j][0])for j in sorted(A))
def sweep(name):
 t,I,Q,C=cuts(name)
 W=[norm(sum(((Q[0][a]&c)==c)<<i for i,c in enumerate(C)))for a in (13,17,28,29,23)]
 print(W)
 V={canon(W)}
 for k in range(1,29):
  a,b,S,Z=relax(t,I,Q,C,k)
  V={canon(w+(z,))for w in V for z in S}
  print(k,min(map(len,V))-4,len(V))
 print(sorted(V,key=len)[:3])
if __name__=='__main__':sweep('double36');sweep('csa5_merged36')
