from chi63_replay import *
import inspect,json
from fractions import Fraction
L=read('child599.kmb')
cut=8393
assert L[cut-1]=='CCX q15 q16 q31'
def run(K):
 V=globals().copy();S=inspect.getsource(replace)
 rr={}; vv={}; hh={}
 def hook(k,g,w,Q,B,u):
  if g=='Z_POW':rr[k]=(w[2],int(w[1][1:]),u,Q[:])
  if g=='HMR' and k>=cut:hh[k]=(int(w[2][1:]),u,Q[int(w[1][1:])])
  if k in (7313,7317,7322,7540,7570,8525):vv[k]=Q[:]
 V['hook']=hook
 S=S.replace("if g=='PUSH_CONDITION':","hook(k,g,words,Q,B,use)\n        if g=='PUSH_CONDITION':")
 exec(S,V)
 R=V['replace'](K,[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)],[{}for _ in range(6112)],cut-1)
 return R,rr,vv,hh
p,pr,pv,ph=run(L)
K=L[:];K[cut-1]='REGISTER r0'
q,qr,qv,qh=run(K)
def summary(f):
 return [(tuple(i for i in range(z.bit_length())if z>>i&1),v.bit_count(),(v&-v).bit_length())for z,v in f.items()]
def affine(C,t,d,u):
 X=[(i,mul(u,w))for i,w in enumerate(C+[one])if i!=t and w]
 T=mul(u,d); keys=sorted(set(T)|{z for tag,v in X for z in v});ids={z:i for i,z in enumerate(keys)}
 pack=lambda a:sum(v<<(N*ids[z])for z,v in a.items())
 A,J,_=cols([(i,pack(v))for i,v in X]);o,b=solve(pack(T),A)
 return len(A),None if o else [j for i,j in enumerate(J) if b>>i&1]
out={}
for k in pr:
 a,t,c,A=pr[k];aa,tt,d,B=qr[k]
 D=add(mul(c,A[t]),mul(d,B[t]))
 if D:
  print('angle read',k,t,'gen', (4*Fraction(a)).denominator!=1,summary(D),'affine control recovery',affine(B,t,D,d),flush=True)
  out[k]=summary(D)
print('finaldata',[(i,summary(add(a,b)))for i,(a,b)in enumerate(zip(p[0],q[0]))if a!=b])
print('final classical differences',sum(a!=b for a,b in zip(p[1],q[1])))
print('hmr changes',[(k,j,summary(add(mul(c,a),mul(qh[k][1],qh[k][2]))))for k,(j,c,a)in ph.items()if mul(c,a)!=mul(qh[k][1],qh[k][2])])
print('phase',summary(add(p[2],q[2])))
Path('mio599_x14_suffix_observers.json').write_text(json.dumps(out))

def word(Q,x):return sum(((w.get(0,0)>>(x-1))&1)<<j for j,w in enumerate(Q))
print('final x14,x56,childx14',word(p[0],14),word(p[0],56),word(q[0],14))
print('HMR count',sum(mul(c,a)!=mul(qh[k][1],qh[k][2])for k,(j,c,a)in ph.items()))
print('phase terms',len(add(p[2],q[2])))
print('angle traces differing from parent x56',[(k,pr[k][1])for k in pr if ((qr[k][3][qr[k][1]].get(0,0)>>13)^(pr[k][3][pr[k][1]].get(0,0)>>55))&1])

from decimal import Decimal, localcontext
pieces=[]
for k in out:
  tag,t,g,A=pr[k]
  if (4*Fraction(tag)).denominator==1:continue
  assert all(m==0 or (f&(1<<13))==0 for m,f in A[t].items())
  toggle=1-2*((A[t].get(0,0)>>13)&1)
  a=Fraction(tag)*toggle
  if a>1:a-=2
  if a< -1:a+=2
  pieces.append((k,t,toggle,a))
tot=sum((v[3]for v in pieces),Fraction(0))
with localcontext() as c:
  c.prec=32
  print('ANGLE_DELTA_TURNS',Decimal(tot.numerator)/Decimal(2*tot.denominator))
  print('ANGLE_SITES',[(k,t,d)for k,t,d,_ in pieces])
