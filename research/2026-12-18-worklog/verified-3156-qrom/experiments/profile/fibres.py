from scan import *
N=3133452
def entry(f):
 guard=True;stack=[];bits=[False]*6112
 q=list(generate(N,22))[1:]+[0]*14;I=(1<<N)-1
 circ=km.Circuit.from_file(str(f))
 for n,line in enumerate(str(circ).splitlines(),1):
  if n==15915:return q,I
  op,*p=line.split()
  if op in ('REGISTER','APPEND_TO_REGISTER','NEG','Z','CZ','CCZ','Z_POW'):continue
  if op=='POP_CONDITION':guard=stack.pop();continue
  cond=guard
  if 'if'in p:cond=cond and bits[int(p[-1][1:])];p=p[:-2]
  if op=='PUSH_CONDITION':stack.append(guard);guard=cond;continue
  if not cond:continue
  a=[int(v[1:])for v in p];t=a[-1];i=a[0]
  if op=='BIT_INVERT':bits[t]=not bits[t]
  elif op=='HMR':bits[t]=False;q[i]=0
  elif op=='X':q[t]^=I
  elif op=='CX':q[t]^=q[i]
  elif op=='SWAP':q[t],q[i]=q[i],q[t]
  elif op in ('CCX','CSWAP'):
   j=a[1];u=q[i]&(q[j] if op=='CCX'else q[j]^q[t])
   q[t]^=u
   if op=='CSWAP':q[j]^=u
  else:raise ValueError(line)
f=Path(sys.argv[1])
assert hashlib.sha256(f.read_bytes()).hexdigest()=='d174b5ad0d2fbfd60f4af03559b5472be634095168368596e285b7f5d21b6e4b'
q,I=entry(f)
assert q[14]&q[28]==0 and q[14]&q[13]&q[17]==0
ctl=[13,17,28,14,1]
def ranks(lines,one=True):
 r=[]
 for x in range(32):
  m=I
  for j,p in enumerate(ctl):m&=q[p] if x>>j&1 else I^q[p]
  if m:r.append((x,m.bit_count(),rank(([m] if one else [])+[m&q[p] for p in lines])))
 print('directions',lines,'constant?',one,'fibres',len(r),'sum',sum(z[-1]for z in r),flush=True)
 print(r)
ranks([j for j in range(36)if j not in ctl])
# One explicit set of 24 data directions, together with the constant, attaining the fiber bound.
ranks([0,2,3,7,8,9,10,11,19,20,25,26,27,30,31,32,33,5,6,12,16,22,4,23])
