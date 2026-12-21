from scores import *
def choose(d,tag):
 pool=defaultdict(list)
 for part in [0,1]:
  N,I=d.export(35,part)
  file=f'{tag}{d.k}.{part}.'+('out' if tag=='b' else ('full'if not part else'prefix'))
  Q0=set(pool)
  for line in open(file):
   j,v=map(int,line.split())
   if v and (not part or I[j] not in Q0):pool[I[j]].append(apply(N,v)>>15)
 return pool
def options(d,b,Q):
 o=[]
 for g in masks(d,b.I):
  if any(y not in Q for y in ids(g&C)):continue
  a=d.support(g)
  if len(a)<2:continue
  for i in range(1<<len(a)):
   w=apply(a,i)
   if w in [0,g]:continue
   gc=express(d.B,g); wc=express(d.B,w)
   R={y:[v for v in Q[y] if not dot(v,gc) and dot(v,wc)] for y in ids(g&C)}
   if all(R.values()):o.append((g,w,gc,wc,R))
 return o
def twin(k):
 d=Hi(k);b=Second(k)
 qa=choose(d,'g');qb=choose(b,'b')
 A=options(d,d,qa);B=options(d,b,qb)
 print('sets',len(A),len(B),len(qb),Counter(map(len,qb.values())))
 S=[]
 for ga,wa,a,u,P in A:
  for gb,wb,e,v,R in B:
   X=[[m for m in t if not dot(m,e) and not dot(m,v)]for t in P.values()]
   Y=[[m for m in t if not dot(m,a) and not dot(m,u)]for t in R.values()]
   out=sum(not t for t in X+Y)
   S.append((out,ga,wa,gb,wb,X,Y))
 S.sort(key=lambda t:t[0]);print('match',Counter(t[0]for t in S).most_common(10),S[0][0]if S else '')
 return d,b,S
if __name__=='__main__':twin(13)
