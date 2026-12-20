import difflib,hashlib,math,sys
from pathlib import Path
import numpy as np,kickmix as km
from fractions import Fraction as F
sys.path.insert(0,'../archive/old/r17/dist')
import expected as e
N=3133452
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
pr=Path('../archive/dac_final/R22.kmb')
assert sha(pr)=='71926f8cd741d8d6003c2d9598e6d8c1f826bc5c8ea3a2c23383f260390962d7'
d=['']+str(km.Circuit.from_file(str(pr))).splitlines()
def col(x):return int.from_bytes(np.packbits(x,bitorder='little'),'little')
def id3(i):return [int(z[1:])for z in d[i].split()[1:4]]
def base(x,retdep=False):
 B={};deps=[]
 for k,v in enumerate(x):
    w=1<<k
    while v:
        j=v.bit_length()
        if j not in B:B[j]=v,w;break
        a,b=B[j];v^=a;w^=b
    if not v:deps.append(w)
 return (B,deps) if retdep else B
def solve(B,x):
 w=0
 while x:
    j=x.bit_length()
    if j not in B:return x,w
    a,b=B[j];x^=a;w^=b
 return 0,w
def ix(x):return [i for i in range(x.bit_length()) if x>>i&1]
def sim(B,targets,Ns=8192,allin=False,changes=None):
 x=np.arange(1,N+1,dtype=np.uint32)if allin else np.r_[np.arange(1,513,dtype=np.uint32),np.random.default_rng(12).integers(513,N+1,Ns-512,dtype=np.uint32)]
 one=(1<<len(x))-1;q=[col((x>>i)&1)for i in range(22)]+[0]*14
 bit=[0]*6200;stack=[1]
 snapshots={}
 stop=max(targets)
 for i,line in enumerate(d[1:],1):
    if i in targets:snapshots[i]=(q.copy()+[one],stack[-1])
    if i==stop:break
    if changes and i in changes:line=changes[i]
    op,*a=line.split()
    enabled=stack[-1]
    if 'if' in a:
        enabled=enabled and bit[int(a[-1][1:])]
        a=a[:-2]
    if op=='PUSH_CONDITION':stack.append(enabled)
    elif op=='POP_CONDITION':stack.pop()
    elif enabled and op in ['X','CX','CCX','CSWAP','SWAP','HMR','BIT_INVERT']:
        args=[int(v[1:]) for v in a];target=args[-1]
        if op=='HMR':q[args[0]]=0;bit[target]=B.get(target,0)
        elif op=='BIT_INVERT':bit[target]^=1
        elif op in ['CSWAP','SWAP']:
            j,k=args[-2:];v=q[j]^q[k]
            if op=='CSWAP':v&=q[args[0]]
            q[j]^=v;q[k]^=v
        else:
            v=one
            for j in args[:-1]:v&=q[j]
            q[target]^=v
 return snapshots
def guard(b,ops):
 inv=['BIT_INVERT b'+str(-b)] if b<0 else []
 return inv+['PUSH_CONDITION if b'+str(abs(b))]+ops+['POP_CONDITION']+inv
def save(name,L):
 C=km.Circuit('\n'.join(L[1:])+'\n')
 C.to_file(name+'.kmb',format='kmb')
 assert str(km.Circuit.from_file(name+'.kmb')).splitlines()==L[1:]
 Path(name+'_abs.py').write_text(pr.with_name('R22_abs.py').read_text().replace(pr.name,name+'.kmb').replace(sha(pr),sha(name+'.kmb')).replace('[{}]*6135','[{}]*'+str(C.num_bits)))
 print(name,sha(name+'.kmb'),C.reaction_depth(),len(C),e.price(name+'.kmb',3.034714522048628e-13))
def gate(ids,ops):
 for b in reversed(ids):ops=guard(b,ops)
 return ops
L=[k for k in range(20000,21709)if d[k].startswith('CCZ q35 ')]
kv=[2201+12*i for i in range(12)]
def taps():
 H={i:1 for i in range(6150)}
 S=sim(H,set(L),Ns=8192);ps=[];codes=[]
 for j in L:
  q=S[j][0];B=base(q)
  assert not q[7]
  codes.append([])
  for v in ps:
   r,c=solve(B,v);assert not r and 7 not in ix(c)
   codes[-1].append(ix(c))
  a,b,c=id3(j)
  ps.append(q[a]^q[b])
 return codes
def feed(j,C):
 return [('X q7' if v==36 else f'CX q{v} q7')+f' if b{kv[i]}'for i,qs in enumerate(C[j])for v in qs]
def walk(s):
 a,b,c=id3(s); ops=[]
 state=0
 for v in (1,3,2,6,7,5,4,0):
  k=(v^state).bit_length()-1;assert (v^state)==1<<k
  ops.append(f'CX q{[a,b,c][k]} q7')
  if v:ops.append('Z_POW q7 '+('1.5'if v==3 else '1.75' if v in [5,6] else '0.25'))
  state=v
 return ops
