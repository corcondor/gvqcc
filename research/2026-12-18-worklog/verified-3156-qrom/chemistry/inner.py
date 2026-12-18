from real import *
def data(k):
 H=len(simulate(k)[2]);q,tr,ph,hist,events=simulate(k,save=True)
 assert q==addr+getwords(k)+[0]*82 and not any(ph)
 init=getwords(k-1)
 G=[F]+addr+[init[i*7+5]^init[i*7+6]for i in range(5)]+[r[4]for r in tr[:H]]
 B=bs(G)
 assert len(B)==17+H
 M=[];W=[]
 for i,p in enumerate(tr):
  pc,w,x,y,z=p
  a,u=red(B,x);b,v=red(B,y)
  if a or b:print(k,i,'dirty control')
  assert not a and not b
  M.append([pc,x,y,z,u,v])
  if i>=H:W.append(z)
 D=delta(k);A=bs(G+W);assert len(A)==len(tr)+17
 for v in D:assert not red(A,v)[0]
 R=[red(A,v)[1]for v in D]
 S=mat(R,17+len(tr))[17:]
 res=G,M,S,R
 return res
def maskx(x):return sum(1<<(16*y+x)for y in range(76+(x<3)))
def rx(u,x):return sum(((u>>(x+16*y))&1)<<y for y in range(76+(x<3)))
mx=[maskx(i)for i in range(16)]
def domain(G):
 a=[i for i in range(16)if rank([(rx(f,0)^rx(f,i))&((1<<76)-1)for f in G])<=1]
 assert len(a)==13 and a[:3]==[0,1,2]
 return sum(mx[i]for i in a)&((1<<1216)-1)
