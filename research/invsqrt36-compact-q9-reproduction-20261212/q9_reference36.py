from pathlib import Path
from fractions import Fraction
import json, re, kickmix
from native_kmb import NativeKMB,Op
from sym import State
from expected import count
from functools import lru_cache
P='compact36.kmb'; K=NativeKMB.read(P)
text=str(kickmix.Circuit.from_file(P)).splitlines()[23:]
assert len(text)==len(K.ops)
A,B=8735,11034
F={int(k):v for k,v in json.load(open('affine_split129.json'))['base'].items()}
W=[35,16,34,21,18,1,27]
q9=9
# Each expression is an XOR of square-free monomials. Optimize the pivot
# choice in a fixed polynomial-splitting model, not a minimum XAG claim.
coeff=[F[i] for i in range(128)]
for j in range(7):
 for i in range(128):
  if i>>j&1:coeff[i]^=coeff[i^(1<<j)]
@lru_cache(None)
def cost(M,space):
 nl=[m for m in M if m.bit_count()>1]
 direct=sum(1 if m.bit_count()==2 else 2*m.bit_count()-3 if m.bit_count()<=space+2 else 2**m.bit_count() for m in nl)
 best=(direct,-1)
 if space:
  for i in range(7):
   z=1<<i
   if not any(m&z for m in nl):continue
   f=tuple(m for m in M if not m&z)
   d=tuple(m^z for m in M if m&z)
   val=cost(f,space)[0] + (cost(d,space-1)[0]*2+1)
   if val<best[0]:best=(val,i)
 return best
def command(op,*wire):return op+' '+' '.join(f'q{x}' for x in wire)
def product(ctrl,t,s):
 if not ctrl:return [command('X',t)]
 if len(ctrl)==1:return [command('CX',ctrl[0],t)]
 if len(ctrl)==2:return [command('CCX',*ctrl,t)]
 if not s:
  w=next(q for q in range(36) if q not in ctrl and q!=t)
  k=(len(ctrl)+1)//2
  u=product(ctrl[:k],w,[]);v=product([w]+ctrl[k:],t,[])
  return u+v+u+v
 s0,*s1=s
 l=[command('CCX',*ctrl[:2],s0)]
 return l+product([s0]+ctrl[2:],t,s1)+l
def emit(M,t,S):
 _,i=cost(M,len(S))
 if i<0:return [k for m in M for k in product([W[j] for j in range(7) if m>>j&1],t,S)]
 z=1<<i; q,*rest=S
 f=tuple(m for m in M if not m&z)
 d=tuple(m^z for m in M if m&z)
 cut=emit(d,q,rest)
 return emit(f,t,S)+cut+[command('CCX',W[i],q,t)]+cut[::-1]
M=tuple(i for i,v in enumerate(coeff) if v)
# q35 is reused as z0=q35 xor q7. Restore the coordinate before entering the suffix.
restore=['CX q7 q35']+emit(M,q9,[14,15,30])+['CCX q7 q35 q9','CX q7 q35','Z q9 if b2703']
loan=Path('loan17.ops').read_text().splitlines()
I=State();I.apply(text[:A]); old=I.fork();new=I.fork()
old.apply(text[A:B],edited=True);new.apply(loan+restore,edited=True)
assert old.q==new.q and old.sign==new.sign and old.rot==new.rot
live=set(re.findall(r'\bb\d+\b',' '.join(text[B:])))
assert all(old.bits.get(x)==new.bits.get(x) for x in live)
# Use demonstrated native opcode numbers and assert exact decoding of edited tape.
names={"SWAP":34,"CCX":49,"CX":33,"X":16,"CZ":32,"Z":17,"HMR":80,"PUSH_CONDITION":1,"POP_CONDITION":1}
for row,o in zip(text,K.ops):
 names[row.split()[0]]=o.raw&127
def encode(row):
 gate,_,cond=row.partition(' if ')
 op,*oper=gate.split()
 w=tuple(int(q[1:]) for q in oper if q.startswith('q'))
 b=next((int(q[1:]) for q in oper if q.startswith('b')),None)
 assert not cond or re.fullmatch(r'b\d+',cond)
 return Op(names[op]+128*bool(cond),w,b,int(cond[1:]) if cond else None)
K.ops=K.ops[:A]+[encode(x) for x in loan+restore]+K.ops[B:]
header=list(K.header);header[2]=max(header[2],2704);K.header=tuple(header)
OUT='q9_reference36.kmb';Path(OUT).write_bytes(K.to_bytes())
out=str(kickmix.Circuit.from_file(OUT)).splitlines()[23:]
assert out[:A]==text[:A] and out[A:A+len(loan)+len(restore)]==loan+restore and out[A+len(loan)+len(restore):]==text[B:]
data=count(OUT);data.update(local_restore_ccx=sum(x.startswith('CCX ') for x in restore),proof_inputs=3133452,all_coins=True,competitive=False)
Path('reference36.json').write_text(json.dumps(data,indent=2)+'\n')
print(data)




