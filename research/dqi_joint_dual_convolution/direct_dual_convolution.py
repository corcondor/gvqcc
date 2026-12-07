"""Coefficient-dual Bezout contraction via joint rank-3 block convolutions.
Exact monic P,N interface of PR #665. Original 4095 public mask words, no supplied
covector or amplitude. Scalar Schur chart restrictions of the parent remain.
"""
from terminal_pivot import *

class Direct(Terminal):
 def dual_cross(self,g,h,m):
  # For high k and low j, d=k-j: F_k += b_d*g_j+a_d*h_j;
  # E_k += b_d*h_j+a_(d-1)*g_j. b_0=1, a_0=Alead.
  n=len(g);a=A[::-1];b=B[::-1];gl=g[:m][::-1];hl=h[:m][::-1];gu=g[m:];hu=h[m:]
  xs,L=lagrange(n-1)
  # <a_(i+1),ell> = x<a_i,ell>+lead(ell)*<a,prod(X+x)>.
  p=poly(xs);assert len(p)==n
  for x,ell in zip(xs,L):
   av=list(zip(a[:n-1],ell));bv=list(zip(b[:n-1],ell))
   gp=[(w,power(x,j)) for j,w in enumerate(gl)];hp=[(w,power(x,j)) for j,w in enumerate(hl)]
   go=[(w,power(x,t)) for t,w in enumerate(gu)];ho=[(w,power(x,t)) for t,w in enumerate(hu)]
   self.linprod(bv,gp,go+ho)
   self.linprod(av,hp,[(w,mul(z,x)) for w,z in go]+ho)
   self.linprod(bv+av,gp+hp,ho)
   self.block_counts['joint_rank3']+=3
  self.linprod(list(zip(a[:n],p)),[(h[0],1)],[(g[-1],1)])
  self.block_counts['joint_corner']+=1
 def joint(self,g,h,rev=False):
  n=len(g);assert n==len(h)
  if n==1:
   self.mx(A[17],h[0],g[0]);self.block_counts['joint_diagonal']+=1;return
  m=n//2
  if not rev:
   self.joint(g[m:],h[m:]);self.dual_cross(g,h,m);self.joint(g[:m],h[:m])
  else:
   self.joint(g[:m],h[:m],True);self.dual_cross(g,h,m);self.joint(g[m:],h[m:],True)
 def coeffdual(self,rev=False):
  V=mat_eval(NODES,17);VT=list(map(list,zip(*V)))
  for arr in (G,J):self.linword(arr,VT,rev)
 def top_add(self):
  for j,w in enumerate(G):self.mx(A[j+1],w,TOP)
 def direct_transform(self,rev=False):
  if not rev:
   self.coeffdual();self.top_add();self.joint(G,J)
  else:
   self.joint(G,J,True);self.top_add();self.coeffdual(True)
 def scan_direct(self):
  arr=[w for e,f in zip([TOP]+J[::-1],G[::-1]) for w in (e,f)]+[J[0]]
  assert len(arr)==35 and len(set(tuple(w) for w in arr))==35
  for k,x in enumerate(EX[:4095]):
   for words in (P,arr):
    for i in range(1,35):self.addconst(words[i],words[0],1)
   self.constant(P[0],power(x,35));flag,cl=self.root(P[0],S[:11])
   for j,q in enumerate(arr[0]):self.cz(flag,q,12*k+j)
   cl();self.constant(P[0],power(x,35))
   for words in (P,arr):
    for i in range(1,35):self.addconst(words[i],words[0],1)
    for i in range(1,35):self.scale(words[i],EX[i])
 def build_direct(self,mode):
  self.frob(P+NUM,2048);self.reduce_c();self.evalrhs();self.evalgens();self.solve_eval();self.evalgens(True);self.record('after_solve')
  self.direct_transform();self.frob(P+NUM,2);self.record('forward')
  if mode=='forward':return
  if mode=='full':self.scan_direct();self.record('scan')
  self.frob(P+NUM,2048);self.direct_transform(True);self.evalgens();self.solve_eval(True);self.evalgens(True);self.evalrhs(True);self.reduce_c();self.frob(P+NUM,2);self.record('reverse')
if __name__=='__main__':
 mode=sys.argv[1];e=Direct();e.build_direct(mode);e.finish();e.record('finish');r=e.save(Path(f'direct_{mode}.kmb'));r['block_counts']=dict(e.block_counts);Path(f'direct_{mode}.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r),flush=True)
