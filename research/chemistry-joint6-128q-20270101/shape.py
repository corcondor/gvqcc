from probe import *
def orth(rows,n):
 b=basis(rows);out=[]
 for i in range(n):
  if i in b:continue
  u=1<<i
  for j in sorted(b):
   if (u&b[j][0]).bit_count()%2:u|=1<<j
  out.append(u)
 return out
def parity(x):return x.bit_count()&1
def mult(xs,m):
 a=0
 for i in inds(m):a^=xs[i]
 return a
def shape(folder,k,case):
 lines,g,cut,err=run(folder,k,case)
 w=max(i for i,x in enumerate(cut) if x)+1
 q=[1<<i for i in range(w)]
 cs=[];tr=[]
 for line in lines[g[0][0]:]:
  op,*ar=line.split()
  if op=='HMR':break
  if op=='CX':
   i,j=[int(x[1:]) for x in ar];q[j]^=q[i]
  if op=='CCX':
   i,j,t=[int(x[1:]) for x in ar];cs.extend([q[i],q[j]]);q[t]^=1<<(w+len(tr));tr.append(t)
 assert all(v<1<<w for v in cs)
 for i,x in enumerate(cs):assert mult(cut,x)^g[i//2][2+i%2] in (0,M)
 cols=[sum((x>>i&1)<<j for j,x in enumerate(q)) for i in range(w+len(tr))]
 inv=basis(cols[:w]);out=cols[w:];targets=[red(inv,x)[1] for x in out]
 for t in targets:assert not any(parity(t&x) for x in cs)
 C=[x for x in cs]+[1<<w]
 V=[mult(cut+[0]*(w-128)+[M] if w>=128 else cut[:w]+[M],x) for x in C]
 return lines,g,cut,err,w,cs,cols,inv,out,targets,C,V
