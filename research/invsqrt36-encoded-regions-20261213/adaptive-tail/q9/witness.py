"""Check upper bound directions in original early36 parent."""
import sys,hashlib,json
from pathlib import Path
sys.path.insert(0,sys.argv[1]);import kickmix,itertools
source=Path(sys.argv[2]);sha=hashlib.sha256(source.read_bytes()).hexdigest()
assert sha=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
s=str(kickmix.Circuit.from_file(str(source))).splitlines()[23:]
C=[35,16,34,21,18,1,27,7]
exec(open('check.py').read().split('raw=list')[0])
g=GF()
for v in V+U+[ALL]:g.add(v)
def coord(x):
 a=0
 while x:
  k=x.bit_length()
  if k not in g.b:return None
  z,b=g.b[k];a^=b;x^=z
 return (a>>8)&511
assert sum(x.startswith('CCX')for x in s[10829:11077])==9
assert [i for i in range(10829,11077)if s[i].startswith('CCZ')]==[11020]
total=0
for state in itertools.product(range(2),repeat=5):
 bits=dict(zip(['b534','b2711','b2712','b2713','b2714'],state))
 q={i:v for i,v in zip(C,V)}
 q.update({9:0,14:0,15:0,30:0})
 enabled=1
 for i in range(10829,11077):
  op=s[i].split();w=[int(x[1:])for x in op if x.startswith('q')]
  if op[0]=='PUSH_CONDITION':enabled=bits[op[-1]];continue
  if op[0]=='POP_CONDITION':enabled=1;continue
  if not enabled:continue
  if op[0]=='CCX':
   a,b,c=w;x=q[a]&q[b]
   assert coord(x) is not None
   q[c]^=x
  if op[0]=='CX':
   a,b=w;q[b]^=q[a]
  if op[0]=='X':q[w[0]]^=ALL
  if op[0]=='HMR':q[w[0]]=0
  if op[0]=='SWAP':
   a,b=w;q[a],q[b]=q[b],q[a]
  if op[0] in ('CCX','CCZ'):total+=1
 assert q[9]==Z and all(q[a]==v for a,v in zip(C,V)) and not any(q[a] for a in (14,15,30))
assert total==32*9.5
print('Parent data, workspace, product span and cost checked. 32 local guard histories, paid = 9.5')
