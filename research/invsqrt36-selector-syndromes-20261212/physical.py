from stages import *
import sym
def legal(k,S):
 # Hyperplane contains all inputs needed for last gate, earlier outputs and desired sign seed V.
 A=k.U;ops=k.ops;last=ops[-1]
 M=basis(A)[0];V=S[-2]
 keep=V+[S[-1][len(V)]]+[combine(A,r)for r in last]
 masks=[solve(M,x) for x in keep];L=[v&((1<<21)-1) for v in masks]
 R=basis([sum((v>>j&1)<<i for i,v in enumerate(L))for j in range(1,21)])[1]
 for m in sorted([2*r for r in span(R)[1:]],key=lambda x:(x.bit_count(),x)):
  t=inds(m)[-1]
  U=[x^(A[t] if m>>j&1 else 0) for j,x in enumerate(A[:-1]) if j!=t]
  if solve(basis(quad(U))[0],A[t])==None:continue
  assert len(trim(U+[A[-1]]+V))==21
  F=closure(V+[S[-1][len(V)]],U+[A[-1]])
  if len(F)==21:
   assert len(trim(U+[A[-1]]+F))==21
   yield m,t,F
def start(k,S,z):
 m,t,F=z
 o=['CX q31 q18','X q18']
 wires=[36]+lt.NOMINAL[1:21]
 V=k.U[:-1]
 for j,(a,b,c) in enumerate(k.ops[:10],11):
  tr=lambda ids:[wires[h]for h in ids]
  o+=lt.product(tr(a),tr(b),wires[j])+lt.pulse(tr(c),wires[j])
 for j in inds(m):
  if j!=t:o+=lt.pulse([wires[t]],wires[j]);V[j]^=V[t]
 o+=[f'HMR q{wires[t]} b2099']+lt.guard(2099,lt.correct({wires[i]:V[i]for i in range(1,len(V))if i!=t},V[t]))
 V[t]=0
 r=basis(V)[0]
 a,b,c=[[wires[h]for h in inds(solve(r,combine(k.U,l)))]for l in k.ops[-1]]
 o+=lt.product(a,b,wires[t])+lt.pulse(c,wires[t])
 V[t]=k.U[-1]
 o+=change(V,F,wires)
 keep=len(S[-2])+1
 o+=erase(F,wires,keep,2100)
 return o,wires[:keep],F[:keep]
def check(V,q,o,sign=None):
 u=sym.State();u.q=[{} for i in range(36)]
 for j,t in enumerate(lt.INPUT[1:],1):u.q[t]=sym.scalar(X[j])
 u.apply(o,True)
 assert not u.rot and u.sign==(sign or {}) and len(u.hmr)==len(set(u.hmr))
 assert all(u.q[q[i]]==sym.scalar(V[i])for i in range(1,len(V))) and all(not u.q[t]for t in range(36) if t not in q)
def setup():
 sym.N=len(data);sym.ALL=one;sym.ONE=sym.scalar(one)
def run():
 setup();out={}
 for k,C,T,S in iterate():
  zs=list(legal(k,S));U=S[-2]
  if not zs: print(k.i,'empty',flush=True);out[k.i]=None;continue
  o,q,W=start(k,S,zs[0])
  assert U+[T[-1]]==W
  check(W,q,o)
  assert sum(r.startswith('CCX')for r in o)==11
  out[k.i]=[len(zs),inds(zs[0][0]),len(o),len(W)-1]
  print(k.i,*out[k.i],flush=True)
 Path('places.json').write_text(json.dumps(out))
if __name__=='__main__':run()
