import itertools
import numpy as np,sys
N=int(sys.argv[1])
x=np.random.default_rng(982).choice(np.arange(1,3133453,dtype=np.uint32),N,replace=False);one=(1<<N)-1
q=[int.from_bytes(np.packbits((x>>i)&1,bitorder='little'),'little') for i in range(22)]+[0]*14+[one]
stack=[True];b=[False]*6112
snap=[]
for i,x in enumerate(open(sys.argv[2] if len(sys.argv)>2 else 'd.kmx'),1):
 if i>=21200:break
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
stop={602,594,596,581,589}
stop.update({2200+12*j+k for k in [1,3,5] for j in range(13)})
ts=[i for i,z in enumerate(snap) if z[3] in stop and z[0]<21200]
assert len(ts)==44
for i,j in zip(ts,ts[1:]):
 a,q,k,b,_,_=snap[i];y=q[k]
 c,p,l,d,_,_=snap[j];p=p.copy();p[l]=0
 emit(a,b,d,-5,0)
 W=[v for v in p if v]+[one]
 for x in W:emit(0,0,0,-1,x)
 for x,v in itertools.combinations(W[:-1],2):emit(0,0,0,-1,x&v)
 for x,v,z in itertools.combinations(W[:-1],3):emit(0,0,0,-1,x&v&z)
 for t in range(j,i,-1):
  a,q,k,bm,s,arg=snap[t]
  if arg:continue
  for h in ([k]if s<0 else [k,s]):
   for z in q:
    if z and q[h]:emit(0,0,0,-1,z&q[h])
 emit(c,b,d,d,y)
