# Independent arithmetic model, NOT a quantum circuit.
import functools,random,json

W=[[2308,3015,2308],[74,1010,74],[1421,632,1421],[3536,1997,3536],[1463,1235,1463],[3772,3676,3772],[1971,1010,1971],[2974,1404,2974],[3350,2036,3350],[334,3303,334],[2819,792,2819]]
def gf(a,b):
 z=0
 while b:
  if b&1:z^=a
  b>>=1;a<<=1
  if a&4096:a^=0x1053
 return z
exp=[1]
for i in range(4094):exp.append(gf(exp[-1],2))
assert len(set(exp))==4095
log=[0]*4096
for i,v in enumerate(exp):log[v]=i
exp*=2
def m(a,b):return exp[log[a]+log[b]] if a and b else 0
def inv(a):return exp[4095-log[a]]
def add(a,b):return [(a[i] if i<len(a) else 0)^(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def school(a,b):
 z=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]^=gf(x,y)
 return z
def public(a,b):
 z=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]^=m(x,y)
 return z
@functools.lru_cache(None)
def table(n):
 points=list(range(n));v=[]
 for x in points:
  l=[1]
  for j in range(n-1):l.append(m(l[-1],x))
  v.append(l)
 lag=[]
 for i,x in enumerate(points):
  p=[1];q=1
  for j,y in enumerate(points):
   if i!=j:p=public(p,[y,1]);q=m(q,x^y)
  lag.append([m(a,inv(q)) for a in p])
 return v,lag
def dot(a,b):
 z=0
 for x,y in zip(a,b):z^=m(x,y)
 return z
class Count:
 def __init__(self):self.n=0
 def mul(self,a,b,known_a=False,known_b=False):
  if known_a or known_b:return public(a,b)
  N=len(a)+len(b)-1;self.n+=N
  v,lag=table(N);p=[m(dot(a,row),dot(b,row)) for row in v]
  return [dot(p,ls) for ls in zip(*lag)]
def blocked(A,W,P,Q):
 c=Count();a=A[0];b=[1];e=[1];f=[0]
 for j in range(1,len(A)):
  na=add(c.mul(A[j],a),public(W[j],e));nb=c.mul(A[j],b,known_b=(j==1))
  if j>1:nb=add(nb,public(W[j],f))
  a,b,e,f=na,nb,a,b
 start=c.n
 R=add(c.mul(a,P),public(W[0],c.mul(b,Q)));S=add(c.mul(e,P),public(W[0],c.mul(f,Q)))
 return R,S,start,c.n-start
def sequential(A,W,P,Q):
 c=Count()
 for a,w in zip(A,W):P,Q=add(c.mul(a,P),public(w,Q)),P
 return P,Q,c.n
def reference(A,W,P,Q):
 for a,w in zip(A,W):P,Q=add(school(a,P),school(w,Q)),P
 return P,Q
def main():
 rng=random.Random(20261202)
 for j in range(256):
  A=[[rng.randrange(4096) for _ in range(2)] for _ in W];P=[rng.randrange(4096) for _ in range(23)];Q=[rng.randrange(4096) for _ in range(22)]
  if j%17==0:A[j%11]=[0,0]
  if j%13==0:P[-1]=Q[-1]=0
  if j%19==0:P=[0]*23
  if j%23==0:Q=[0]*22
  R,S,z=sequential(A,W,P,Q);T,U,b,a=blocked(A,W,P,Q)
  assert (R,S)==(T,U)==reference(A,W,P,Q)
  assert (z,b,a)==(319,138,130)
 print(json.dumps({'tests':256,'mismatch':0,'group_old_mul':319,'group_new_mul':268,'CCX_model_saving':2142,'note':'arithmetic model, no reversible erasure or physical replacement'}))
if __name__=='__main__':main()
