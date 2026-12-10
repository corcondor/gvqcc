"""NOT ADOPTED: factor backward Schur substitution into shared reciprocal episodes.
Original: x = r/(b*d)+K/d. New: x=(r+b*K)/d/b.
Zero-totalization differs off-chart. Native regression: 13/128 stress phase differences.
"""
from direct_dual_convolution import *
class FusedBack(Direct):
 def pair_scale(self,k,scalar,recip,multiply):
  flag,cl=self.root(scalar,S[3:14]);[self.x(q) for q in scalar];self.cx(flag,scalar[0]);self.cx(flag,recip[0])
  src,other=(scalar,recip) if multiply else (recip,scalar)
  for arr in (G,J):
   self.mx(arr[k],src,K);self.swapword(arr[k],K);self.erase_prod(arr[k],other,K)
  self.cx(flag,recip[0]);self.cx(flag,scalar[0]);[self.x(q) for q in scalar];cl()
 def back_add(self,k):
  for arr in (G,J):
   for i in range(k+1,17):self.mx(A[i],arr[i],K,inv(NODES[k]^NODES[i]))
   self.mx(B[k],K,arr[k]);coins=[self.hmr(q) for q in K];self.tmp=S[:3]
   for i in range(k+1,17):
    h=inv(NODES[k]^NODES[i]);self.product_debt([1<<q for q in A[i]],[1<<q for q in arr[i]],[(l,r,mul(v,h)) for l,r,v in T42],coins)
 def d_episode(self,k,multiply):
  self.derivative(k);self.invadd(D,R,S)
  if not multiply:self.pair_scale(k,D,R,False)
  self.mx(B[k],R,K)
  for i in range(k+1,17):self.mx(K,A[i],B[i],inv(NODES[i]^NODES[k]))
  self.erase_prod(B[k],R,K)
  if multiply:self.pair_scale(k,D,R,True)
  self.inverase(D,R,S);self.derivative(k)
 def b_episode(self,k,multiply):
  self.invadd(B[k],R,S)
  if not multiply:self.pair_scale(k,B[k],R,False)
  self.mx(A[k],R,K)
  for i in range(k+1,17):self.mx(K,B[i],A[i])
  self.addconst(K,A[17],1);self.erase_prod(A[k],R,K)
  if multiply:self.pair_scale(k,B[k],R,True)
  self.inverase(B[k],R,S)
 def solve_eval(self,rev=False):
  if not rev:
   for k in range(16):self.shear(k);self.update(k,True);self.scale_tail(k,-1,-1)
   self.terminal(False)
   for k in range(15,-1,-1):
    self.scale_tail(k,1,-1);self.back_add(k);self.d_episode(k,False);self.b_episode(k,False)
  else:
   for k in range(16):
    self.b_episode(k,True);self.d_episode(k,True);self.back_add(k);self.scale_tail(k,-1,1)
   self.terminal(True)
   for k in range(15,-1,-1):self.scale_tail(k,1,1);self.update(k,True);self.shear(k)
if __name__=='__main__':
 mode=sys.argv[1];e=FusedBack();e.build_direct(mode);e.finish();e.record('finish');r=e.save(Path(f'fusedback_{mode}.kmb'));r['block_counts']=dict(e.block_counts);Path(f'fusedback_{mode}.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r),flush=True)
