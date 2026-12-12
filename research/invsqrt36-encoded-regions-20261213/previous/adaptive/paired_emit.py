"""Two-row circuit with an explicit combined carry w2 and adaptive histories.
Args: parent KMB, output KMB, path to base/ from the early36 package.
All indices omit the first 23 register declarations. See accompanying NOTICE.
"""
import sys, pathlib, kickmix, json
sys.path.insert(0,sys.argv[3] if len(sys.argv)>3 else '../base')
import sym
from expected import count
from native_kmb import NativeKMB
from inv_guard import audit
import hashlib

def generate(w):
 r=[]
 wire=[35,16,34,21,18,1,27]
 C=[29,25,31,22,32,0,3,4]
 D=[25,31,22,32,0,3,4,19]
 def emit(x):r.append(x)
 def x(i):emit(f'X q{i}')
 def cx(i,j):emit(f'CX q{i} q{j}')
 def ccx(i,j,k):emit(f'CCX q{i} q{j} q{k}')
 def phase(i,b):emit(f'Z q{i} if b{b}')
 def hmr(i,b):emit(f'HMR q{i} b{b}')
 def push(b):emit(f'PUSH_CONDITION if b{b}')
 def pop():emit('POP_CONDITION')
 def inv(b):emit(f'BIT_INVERT b{b}')
 def forward(V,i,p,out,prior=None,pre=False,undo=False):
  # V[i]=z_i on exit; the combined branch may have prepared it already.
  t=V[i]
  if not pre:cx(p,t)
  if i<7:
   a=wire[i]
   cx(p,a);ccx(a,t,out);cx(p,a)
  else:
   x(p);ccx(p,t,out);x(p)
  cx(p,out)
  if prior is not None:phase(out,prior)
  if undo:cx(p,t)
 def free(V,i,p,out,coin):
  # Erase carry c_{i+1} or d_{i+1} against live predecessor.
  a,t=wire[i],V[i]
  cx(p,out);hmr(out,coin)
  emit(f'CZ q{a} q{t} if b{coin}')
  emit(f'CZ q{p} q{t} if b{coin}')
 def cubic(V,i,p):
  # c_{i+2}=a_{i+1} z_{i+1} + (1+z_{i+1})(p+(a_i+p)z_i)
  a,b=wire[i:i+2];s,t=V[i:i+2]
  emit(f'CZ q{b} q{t}')
  x(t);emit(f'CZ q{p} q{t}');cx(p,a)
  emit(f'CCZ q{a} q{s} q{t}')
  cx(p,a);x(t)
 def shift(i):
  if i<6:cx(wire[i+1],D[i])
  elif i==6:x(D[i])
  if i<7:cx(2,D[i])
  cx(11,D[i])
 def convert0():
  cx(35,29);cx(2,29);cx(11,29)
 r.extend(w[9313:9339])
 # c3 remains in q9. q22 is returned to y3 immediately after c4.
 forward(C,0,24,14,431)
 forward(C,1,14,15,432)
 forward(C,2,15,9)
 forward(C,3,9,30,434,undo=True)
 free(C,1,14,15,2213)
 free(C,0,24,14,2212)
 forward(C,4,30,14,435)
 forward(C,5,14,15,436)
 cx(9,22);free(C,3,9,30,2215);cx(9,22)
 forward(C,6,15,30,437)
 forward(C,7,30,19)
 free(C,6,15,30,2218)
 free(C,5,14,15,2217)
 hmr(14,2216);push(2216);cx(9,22);cubic(C,3,9);cx(9,22);pop()
 # Feed the d-row directly. q9 is now w2=c3+d2 instead of c3.
 convert0()
 for i in range(8):shift(i)
 forward(D,0,29,14,424)
 forward(D,1,14,15)
 cx(15,9);cx(9,22)
 # Old coins with equal values require only the joint carry.
 phase(9,433);phase(15,433);phase(15,425)
 forward(D,2,15,30,426,pre=True)
 hmr(9,2214)
 # m=1: restore c1 only, settle c3 with c1, and use even d anchors.
 push(2214)
 emit('Z q15')
 cx(29,D[0]);shift(0);cx(14,D[1]);shift(1);convert0()
 forward(C,0,24,9,pre=True)
 cubic(C,1,9)
 free(C,0,24,9,2715)
 convert0();shift(1);cx(14,D[1]);shift(0);cx(29,D[0])
 free(D,0,29,14,2224)
 forward(D,3,30,14,427)
 free(D,2,15,30,2226)
 forward(D,4,14,30,428)
 forward(D,5,30,9,429)
 free(D,4,14,30,2228)
 forward(D,6,9,30,430)
 x(24);cx(2,24)
 forward(D,7,30,2)
 free(D,6,9,30,2230)
 for i,p,t,b in [(4,14,9,2229),(2,15,14,2227),(0,29,15,2225)]:
  hmr(t,b);push(b);cubic(D,i,p);pop()
 pop()
 # m=0: d4 anchor. Recompute d1,d2 only when d4's measurement is set.
 inv(2214);push(2214)
 forward(D,3,30,9,427)
 free(D,2,15,30,2716);free(D,1,14,15,2717);free(D,0,29,14,2718)
 forward(D,4,9,14,428);forward(D,5,14,15,429)
 forward(D,6,15,30,430);x(24);cx(2,24);forward(D,7,30,2)
 free(D,6,15,30,2719);free(D,5,14,15,2720);free(D,4,9,14,2721)
 hmr(9,2722);push(2722)
 forward(D,0,29,14,pre=True)
 forward(D,1,14,15,pre=True)
 cubic(D,2,15)
 free(D,1,14,15,2723)
 free(D,0,29,14,2724)
 pop();pop();inv(2214)
 # Raw interface of the next region.
 cx(29,35);x(29)
 return r

def run(parent,child):
 p=pathlib.Path(parent)
 assert hashlib.sha256(p.read_bytes()).hexdigest()=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
 parse=lambda fn:str(kickmix.Circuit.from_file(str(fn))).splitlines()
 head=parse(p)[:23];s=parse(p)[23:]
 a,b=9313,9561
 v=generate(s)
 kickmix.Circuit('\n'.join(head+s[:a]+v+s[b:])+'\n').to_file(str(child),format='kmb')
 t=parse(child);assert t[:23]==head
 t=t[23:];e=a+len(v)
 assert t[:a]==s[:a] and s[b:]==t[e:]
 L=sym.State();L.apply(s[:a]);R=L.fork()
 L.apply(s[a:b],True);R.apply(t[a:e],True)
 assert all(len(z.hmr)==len(set(z.hmr)) for z in [L,R])
 delta=sym.add(L.sign,R.sign)
 dif=[i for i in range(36) if L.q[i]!=R.q[i]]
 diffbits={x for x in L.bits.keys()|R.bits.keys() if L.bits.get(x,{})!=R.bits.get(x,{})}
 live=diffbits.intersection(' '.join(s[b:]).split())
 assert not (delta or dif or live or L.rot or R.rot or L.stack!=R.stack),(list(delta),dif,live)
 def describe(fn,end):
  k=NativeKMB.read(fn)
  B,guards,*_=audit(k);counts=count(str(fn))
  paid=sum(B.prob(guards[j]) for j in range(a,end) if k.ops[j].raw&127 in (48,49,50))
  counts.update(window=[a,end],window_paid=paid)
  return counts
 print(json.dumps(dict(parent=describe(p,b),child=describe(child,e),inputs=sym.N,
  checked='all independent coins as Boolean polynomials; fresh symbols preserve disabled bits',
  parent_hmr=len(L.hmr),child_hmr=len(R.hmr),zero_exit_qubits=[i for i,v in enumerate(R.q) if not v],
  phase_mismatches=len(delta),data_mismatches=dif,live_bit_mismatches=sorted(live),
  adopted=False,status='PASS'),indent=2))
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else '../early36.kmb',sys.argv[2] if len(sys.argv)>2 else 'pair_test.kmb')
