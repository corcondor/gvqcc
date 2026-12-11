"""Last 1x1 Schur complement evaluated as a determinant, without division by B(p).
For monic linear B and linear A, det = B(p)*A_lead + A(p).
This removes the otherwise unnecessary shear at the final pivot; not a total-chart solver.
"""
from forney_fast import *
class Terminal(Fast):
 def terminal(self,reverse):
  k=16
  self.mx(B[k],A[17],K);self.addconst(A[k],K,1);self.invadd(K,R,S)
  flag,cl=self.root(K,S[3:14]);[self.x(q) for q in K];self.cx(flag,K[0]);self.cx(flag,R[0])
  src,other=(K,R) if reverse else (R,K)
  for arr in (G,J):
   self.mx(arr[k],src,D);self.swapword(arr[k],D);self.erase_prod(arr[k],other,D)
  self.cx(flag,R[0]);self.cx(flag,K[0]);[self.x(q) for q in K];cl();self.inverase(K,R,S)
  self.addconst(A[k],K,1);self.erase_prod(B[k],A[17],K)
 def solve_eval(self,rev=False):
  if not rev:
   for k in range(16):self.shear(k);self.update(k,True);self.scale_tail(k,-1,-1)
   self.terminal(False)
   for k in range(15,-1,-1):
    self.scale_tail(k,1,-1);self.pivot_scale(k,False);self.pivot_add(k);self.update(k,False);self.shear(k)
  else:
   for k in range(16):
    self.shear(k);self.update(k,False);self.pivot_add(k);self.pivot_scale(k,True);self.scale_tail(k,-1,1)
   self.terminal(True)
   for k in range(15,-1,-1):self.scale_tail(k,1,1);self.update(k,True);self.shear(k)
if __name__=='__main__':
 mode=sys.argv[1];e=Terminal();e.build_full(mode);e.finish();e.record('finish');r=e.save(Path(f'terminal_{mode}.kmb'));r['block_counts']=dict(e.block_counts);print(json.dumps(r),flush=True);Path(f'terminal_{mode}_receipt.json').write_text(json.dumps(r,indent=2)+'\n')
