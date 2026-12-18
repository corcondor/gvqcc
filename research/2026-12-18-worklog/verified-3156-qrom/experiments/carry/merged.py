import numpy as np,sys
N=int(sys.argv[1])
x=np.random.default_rng(982).choice(np.arange(1,3133453,dtype=np.uint32),N,replace=False);one=(1<<N)-1
q=[int.from_bytes(np.packbits((x>>i)&1,bitorder='little'),'little') for i in range(22)]+[0]*14+[one]
stack=[True];b=[False]*6112
snap=[]
for i,x in enumerate(open(sys.argv[2] if len(sys.argv)>2 else 'd.kmx'),1):
 op,*a=x.split();enable=stack[-1]
 if 'if' in a:enable=enable and b[int(a[-1][1:])];a=a[:-2]
 if op=='PUSH_CONDITION':stack.append(enable);continue
 if op=='POP_CONDITION':stack.pop();continue
 if not enable or not op in 'X CX CCX SWAP CSWAP HMR BIT_INVERT CCZ'.split():continue
 ar=[int(v[1:]) for v in a];r=ar[0];w=ar[-1];s=ar[-2] if len(ar)>1 else -1
 if i>=18230 and op in ['CCX','CSWAP','CCZ','HMR']:
  snap.append((i,q.copy(),(r if op=='HMR' else w),w if op=='HMR' else -1, s if op=='CSWAP' else -1,ar if op=='CCZ' else None))
 if op=='BIT_INVERT':b[r]=not b[r]
 if op=='HMR':q[r]=0;b[w]=False
 if op=='X':q[r]^=one
 if op=='CX':q[w]^=q[r]
 if op=='CCX':q[w]^=q[r]&q[s]
 if op=='SWAP':q[w],q[r]=q[r],q[w]
 if op=='CSWAP':v=q[r]&(q[s]^q[w]);q[s]^=v;q[w]^=v
snap.append((i+1,q.copy(),-1,-1,-1,None))
def emit(pc,k,j,b,v):
 import struct
 sys.stdout.buffer.write(struct.pack('iiii',pc,k,j,b)+v.to_bytes(N//8,'little'))
def controls(pc,q,bi):
 f={594:((18,30),(18,25),(1,31)),596:((9,34),(24,34),(21,29)),581:((18,30),(31,),(22,)),589:((9,34),(29,),(25,)),602:((24,21),(0,),(16,34))}
 if 2200<=bi<2352 and (bi-2200)%12 in (1,3,5):
  rg=[L.split() for L in lines[pc:pc+14] if L.startswith('CCZ')]
  assert rg
  a,b,c=[int(v[1:]) for v in rg[0][1:4]]
  if a==35:return q[a],q[b],q[c]
  if a==34:return q[a]^q[9],q[b],q[c]
  if a==18:return q[a]^q[30],q[b],q[c]
  assert False
 if bi in f:
  return tuple(q[p[0]]^(0 if len(p)==1 else q[p[1]])for p in f[bi])
 return None
lines=open('d.kmx').readlines()
for pc,q,k,bi,s,arg in snap[::-1]:
 if arg is not None:
  emit(pc,-2,-2,-2,q[arg[0]]&q[arg[1]]&q[arg[2]])
  continue
 if bi>=0 and (pc<=21197 or pc in [33721,33784]):emit(pc,k,k,bi,q[k])
 h=controls(pc,q,bi)
 if h:
  for a,b in [(0,1),(1,2),(2,0)]:
   for j,u in enumerate(q[:36]):
    if j!=k and u:emit(pc,-4,j,-1,h[a]&h[b]&u)
 for t in (range(37) if k<0 else [k,s] if s>=0 else [k]):
  for j,u in enumerate(q):
   if k<0 and j>t or j==t and j!=36:continue
   v=u&q[t]
   if v:emit(pc,t,j,-1,v)
