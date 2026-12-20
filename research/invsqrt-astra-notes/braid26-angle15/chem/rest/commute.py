from model import *
import sys
def chunks(t):
 l=[]
 for o in t.ops:
  if (o.raw&127) in (17,33):
   l.append(o);continue
  if l:yield l;l=[]
  yield o
 if l:yield l
def decode(l):
 X={};Y=set()
 for o in l:
  w=o.wires;d=w[-1];s=w[0]if len(w)==2 else 128
  X[d]=X.get(d,1<<d)^X.get(s,1<<s)
 return {i:v for i,v in X.items()if v!=1<<i}
def groups(X):
 D=sum(1<<d for d in X);Y={}
 while D:
  Q=D&-D
  while 1:
   T=Q
   for i in ids(D):
    if Q&(X[i]|1<<i):T|=X[i]|1<<i
   T&=D
   if Q==T:break
   Q=T
  yield {d:X[d]for d in ids(Q)}
  D^=Q
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):
  t=load(k);S=Counter();count=0
  for l in chunks(t):
   if not isinstance(l,list):continue
   count+=len(l)
   for g in groups(decode(l)):
    S[len(g)]+=sum(v.bit_count()-1 for i,v in g.items())
  print(k,len(t.ops),count,S.most_common(),flush=True)
