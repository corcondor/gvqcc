"""Phase-only symmetric Bezoutian pair oracle. Exact #665 predecessor's phase fixture ABI.
No raw-S splice. Compare with unmodified persistent emitter, all counts measured.
"""
from emit import *
import functools

@functools.lru_cache(None)
def trmat():
 return tuple(tuple(j for j in range(12) if tr(mul(1<<i,1<<j))) for i in range(12))

class Fused(Emit):
 def tracepair(self,a,b):
  for i,js in enumerate(trmat()):
   for j in js:self.gop(32,a[i],b[j])
 def muldebt(self,a,b,c,k=1):
  self.tmp=S[:3];self.product_debt([1<<q for q in a],[1<<q for q in b],[(l,r,mul(w,k)) for l,r,w in T45],c)
 def updates(self,k,phase):
  self.derivative(k);self.invadd(D,R,S)
  for arr in (A,U,V):
   self.maddc(arr[k],R,C)
   if phase and arr is U:
    self.derivative(k);self.invadd(A[k],D,S)
    self.phase3(C,V[k],D)
    self.inverase(A[k],D,S);self.derivative(k)
   for i in range(k+1,len(arr)):self.maddc(C,B[i],arr[i],inv(NODES[i]^NODES[k]))
   self.erase_prod(arr[k],R,C)
  self.inverase(D,R,S);self.derivative(k)
 def terminal(self):
  k=N-1;j=N;h=inv(NODES[k]^NODES[j]);self.maddc(A[k],B[j],D,h);self.maddc(B[k],A[j],D,h)
  self.invadd(D,R,S);self.maddc(U[k],R,C);self.tracepair(C,V[k]);self.erase_prod(U[k],R,C);self.inverase(D,R,S)
  coins=[self.hmr(q) for q in D];self.muldebt(A[k],B[j],coins,h);self.muldebt(B[k],A[j],coins,h)
 def build(self,terminal=False):
  n=N-int(terminal)
  for k in range(n):self.shear(k);self.updates(k,True);self.scaling(k)
  if terminal:self.terminal()
  for k in range(n-1,-1,-1):self.scaling(k,True);self.updates(k,False);self.shear(k)
  self.finish()

class Determinant(Fused):
 def updates(self,k,phase):
  if not phase:return super().updates(k,False)
  self.derivative(k);self.maddc(A[k],D,C);self.derivative(k)
  self.invadd(C,R,S)
  self.derivative(k);self.erase_prod(A[k],D,C);self.derivative(k)
  self.maddc(U[k],R,C);self.tracepair(C,V[k]);self.maddc(A[k],C,D)
  for i in range(k+1,len(U)):self.maddc(D,B[i],U[i],inv(NODES[i]^NODES[k]))
  self.erase_prod(A[k],C,D);self.erase_prod(U[k],R,C)
  self.maddc(A[k],R,D)
  for arr in (A,V):
   self.maddc(arr[k],D,C)
   for i in range(k+1,len(arr)):self.maddc(C,B[i],arr[i],inv(NODES[i]^NODES[k]))
   self.erase_prod(arr[k],D,C)
  self.erase_prod(A[k],R,D)
  self.derivative(k);self.maddc(A[k],D,C);self.derivative(k)
  self.inverase(C,R,S);self.derivative(k);self.erase_prod(A[k],D,C);self.derivative(k)

class MixedGauge(Fused):
 def shear_gauge(self,k,reverse):
  self.invadd(A[k],R,S)
  if reverse:
   self.maddc(V[k],A[k],C)
   for q,r in zip(V[k],C):self.sw(q,r)
   self.erase_prod(V[k],R,C)
  self.maddc(B[k],R,C)
  for i in range(k+1,18):self.maddc(C,A[i],B[i])
  self.erase_prod(B[k],R,C)
  if not reverse:
   self.maddc(V[k],R,C)
   for q,r in zip(V[k],C):self.sw(q,r)
   self.erase_prod(V[k],A[k],C)
  self.inverase(A[k],R,S)
 def updates(self,k,phase):
  self.derivative(k);self.invadd(D,R,S)
  self.maddc(A[k],R,C)
  for i in range(k+1,len(A)):self.maddc(C,B[i],A[i],inv(NODES[i]^NODES[k]))
  self.derivative(k)
  self.maddc(V[k],C,D)
  for i in range(k+1,len(V)):self.maddc(D,B[i],V[i],inv(NODES[i]^NODES[k]))
  self.erase_prod(V[k],C,D);self.erase_prod(A[k],R,C)
  self.derivative(k)
  self.maddc(U[k],R,C)
  if phase:self.tracepair(C,V[k])
  for i in range(k+1,len(U)):self.maddc(C,B[i],U[i],inv(NODES[i]^NODES[k]))
  self.erase_prod(U[k],R,C)
  self.inverase(D,R,S);self.derivative(k)
 def build(self,terminal=True):
  for k in range(N-1):self.shear_gauge(k,False);self.updates(k,True);self.scaling(k)
  self.terminal()
  for k in range(N-2,-1,-1):self.scaling(k,True);self.updates(k,False);self.shear_gauge(k,True)
  self.finish()

class BlockGauge(MixedGauge):
 T=S[3:15]
 def minor_terms(self,k,kind):
  if kind==1:
   h=inv(NODES[k]^NODES[k+1]);return [(A[k],B[k+1],h),(B[k],A[k+1],h)]
  j=k+(kind==2);xs=NODES[k:];w=derivative_weights(xs,NODES[j]);return [(a,b,z) for i,z in enumerate(w,k) if z and i!=j for a,b in ((A[j],B[i]),(B[j],A[i]))]
 def minor(self,k,kind,out):
  if kind==1:
   for a,b,h in self.minor_terms(k,kind):self.maddc(a,b,out,h)
  else:
   j=k+(kind==2);xs=NODES[k:];w=derivative_weights(xs,NODES[j]);T=self.T
   for a,arr in ((A[j],B),(B[j],A)):
    for i,z in enumerate(w,k):
     if z:self.addconst(arr[i],T,z)
    self.maddc(a,T,out)
    for i,z in enumerate(w,k):
     if z:self.addconst(arr[i],T,z)
 def minor_debt(self,k,kind,coins,square=False):
  for a,b,h in self.minor_terms(k,kind):
   self.tmp=S[:3];self.product_debt([1<<q for q in a],[1<<q for q in b],[(l,r,power(mul(w,h),2) if square else mul(w,h)) for l,r,w in T45],coins)
 def erase_minor(self,k,kind,out):self.minor_debt(k,kind,[self.hmr(q) for q in out])
 def terminal2(self,k=N-2):
  T=self.T
  self.minor(k,0,D);self.minor(k,2,C);self.maddc(D,C,R);self.erase_minor(k,0,D);self.erase_minor(k,2,C)
  self.minor(k,1,C)
  for i in range(12):
   for j in bits(power(1<<i,2)):self.cx(C[i],R[j])
  self.invadd(R,D,S)
  for a in U[k:k+2]:
   self.maddc(a,D,T)
   for q,t in zip(a,T):self.sw(q,t)
   self.erase_prod(a,R,T)
  for i,j in ((k,k+1),(k+1,k)):
   self.maddc(U[i],C,T);self.tracepair(T,V[j]);self.erase_prod(U[i],C,T)
  self.erase_minor(k,1,C)
  for i,kind in ((k,2),(k+1,0)):
   self.minor(k,kind,C);self.maddc(U[i],C,T);self.tracepair(T,V[i]);self.erase_prod(U[i],C,T);self.erase_minor(k,kind,C)
  for a in U[k:k+2]:
   self.maddc(a,R,T)
   for q,t in zip(a,T):self.sw(q,t)
   self.erase_prod(a,D,T)
  self.inverase(R,D,S)
  self.minor(k,0,D);self.minor(k,2,C);coins=[self.hmr(q) for q in R];self.muldebt(D,C,coins);self.minor_debt(k,1,coins,True);self.erase_minor(k,0,D);self.erase_minor(k,2,C)
 def build(self,terminal=True):
  for k in range(N-2):self.shear_gauge(k,False);self.updates(k,True);self.scaling(k)
  self.terminal2()
  for k in range(N-3,-1,-1):self.scaling(k,True);self.updates(k,False);self.shear_gauge(k,True)
  self.finish()

if __name__=='__main__':
 for mode in sys.argv[1:] or ['shared','terminal','determinant']:
  e=Determinant() if mode=='determinant' else BlockGauge() if mode in ('block','block2_only') else MixedGauge() if mode=='mixed' else Fused()
  if mode=='block2_only':e.terminal2();e.finish()
  else:e.build(mode!='shared')
  r=e.save(Path(__file__).with_name(mode+'.kmb'));Path(__file__).with_name(mode+'.json').write_text(json.dumps(r,indent=2)+'\n');print(mode,r,flush=True)
