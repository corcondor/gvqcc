"""Carry order alternative over [14073,14172). Run with path to folder containing early36.kmb and base/."""
import sys,json,hashlib,kickmix
from pathlib import Path
root=Path(sys.argv[1] if len(sys.argv)>1 else '../deliver')
sys.path.insert(0,str(root/'base'));import sym
from expected import count
def alt(s):
 r=[];add=r.append
 def cx(a,b):add(f'CX q{a} q{b}')
 def x(a):add(f'X q{a}')
 def cc(a,b,c):add(f'CCX q{a} q{b} q{c}')
 def h(a,m):add(f'HMR q{a} b{m}')
 def cz(a,b,m):add(f'CZ q{a} q{b} if b{m}')
 def z(a,m):add(f'Z q{a} if b{m}')
 def tog(t,v):
  for u in v:
   if u<0:x(t)
   else:cx(u,t)
 C=[6,23,7,15,30,14,24]
 Y=[29,25,31,22,32,0]
 A=[[5,33,-1],[5,10,33],[10,24,-1],[33,9],[9],[]]
 def fwd(i):
  p,t=C[i:i+2];y=Y[i]
  cx(p,y);tog(p,A[i]);cc(p,y,t);tog(p,A[i]);cx(p,t);tog(y,A[i])
  z(t,[260,261,262,263,269,270][i])
 def erase(i,m):
  p,t=C[i:i+2];y=Y[i]
  cx(p,t);h(t,m);tog(y,A[i]);tog(p,A[i]);cz(p,y,m);tog(p,A[i]);tog(y,A[i])
 cx(33,10);cc(5,10,24);cx(33,10);x(10);cc(10,24,9);x(10)
 x(22)
 for i in range(5):fwd(i)
 h(24,1796);cx(33,10);cz(5,10,1796);cx(33,10)
 fwd(5);cx(24,3)
 add('Z_POW q24 0.25 if b2124');cc(24,3,4);cz(24,3,272);cx(24,4);z(24,272)
 erase(5,1461);erase(4,1462);erase(3,1463)
 # q15 + c2 = (b+1+c2+p)(b+1+Y2+p)
 cx(7,15);h(15,1464)
 tog(7,[10,-1]);tog(31,[10,-1]);cz(7,31,1464);tog(31,[10,-1]);tog(7,[10,-1])
 h(9,1795)
 # One product p for (1+c2+Y2)[b1464] XOR (1+b)[b1795].
 for m in (1464,1795):
  add(f'BIT_INVERT b2725 if b{m}')
 add('PUSH_CONDITION if b1464');add('BIT_INVERT b2725 if b1795');add('POP_CONDITION')
 add('PUSH_CONDITION if b2725')
 cx(33,10);cc(5,10,24);cx(33,10)
 z(24,1464);cz(24,7,1464);cz(24,31,1464);z(24,1795);cz(24,10,1795)
 h(24,1468);cx(33,10);cz(5,10,1468);cx(33,10);add('POP_CONDITION')
 erase(1,1465);erase(0,1454);x(5);x(10)
 return r
def apply(X,rows):
 i=next(j for j,x in enumerate(rows) if x.startswith('Z_POW'))
 X.apply(rows[:i],True)
 g,b=rows[i].split(' if ');_,q,f=g.split()
 X.rot.append((f,sym.mul(X.bits[b],X.q[int(q[1:])])))
 X.apply(rows[i+1:],True)
def run():
 parent=root/'early36.kmb';child=Path('late_fold36.kmb')
 assert hashlib.sha256(parent.read_bytes()).hexdigest()=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
 parse=lambda p:str(kickmix.Circuit.from_file(str(p))).splitlines()
 t=parse(parent);s=t[23:];a,b=14073,14172
 v=alt(s);e=a+len(v)
 kickmix.Circuit('\n'.join(t[:23]+s[:a]+v+s[b:])+'\n').to_file(str(child),format='kmb')
 y=parse(child);r=y[23:]
 assert t[:23]==y[:23] and s[:a]==r[:a] and s[b:]==r[e:]
 X=sym.State();X.apply(s[:a]);Z=X.fork()
 apply(X,s[a:b]);apply(Z,r[a:e])
 dif={k for k in X.bits.keys()|Z.bits.keys() if X.bits.get(k)!=Z.bits.get(k)}
 assert not dif.intersection(' '.join(s[b:]).split())
 assert all(len(f.hmr)==len(set(f.hmr)) for f in [X,Z])
 assert X.q==Z.q and X.sign==Z.sign and X.stack==Z.stack and X.rot==Z.rot,([i for i in range(36)if X.q[i]!=Z.q[i]],list(sym.add(X.sign,Z.sign)),X.rot==Z.rot)
 print(json.dumps(dict(parent=count(str(parent)),child=count(str(child)),interval=[a,b],child_interval=[a,e],all_inputs=sym.N,
 all_coins_symbolic=True,rotations_matched=True,phase_differences=0,data_differences=0,live_bit_differences=0,status='PASS',adopted=False),indent=2))
if __name__=='__main__':run()
