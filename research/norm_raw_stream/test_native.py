import kickmix as km,numpy as np,random,collections,json,importlib.metadata as md
from pathlib import Path
N=4095; E=[1]*(2*N); L=[-1]*4096
for i in range(N):
 a=E[i]; L[a]=i; E[i+N]=a
 if i+1<N:E[i+1]=(a<<1)^(0x1053 if a&2048 else 0)
assert len(set(E[:N]))==N
def mul(a,b):return E[L[a]+L[b]] if a and b else 0
def batch(seed,kind):
 r=random.Random(seed);cases=[]
 for w in range(36):
  for k in range(2):
   j=(w*11+seed)%63
   if kind==0:
    idx=r.sample(range(N),w) if k==0 else r.sample([i for i in range(N) if i%63==j],w)
   else:
    idx=r.sample([i for i in range(N) if i%63 in (j,(j+1)%63,(j+3)%63)],w)
   es=[r.randrange(1,4096) for _ in idx]
   S=[0]*70
   for a,e in zip(idx,es):
    for t in range(70):S[t]^=mul(e,E[a*(t+1)%N])
   counts=collections.Counter((-a)%63 for a in idx)
   M=[r.randrange(2) for _ in range(49140)]
   if k==1: 
    M[:378]=[0]*378
    M[6*((-j)%63)+(w%6)]=1
   want=sum(M[6*i+b]*((c>>b)&1) for i,c in counts.items() for b in range(6))%2
   Q=[(v>>i)&1 for v in S for i in range(12)]+[0]*49
   cases.append((Q,M,want))
 q,m,p=zip(*cases); q=np.array(q,dtype=bool).T;m=np.array(m,dtype=bool).T;p=np.array(p,dtype=bool)
 c=km.Circuit.from_file('normraw_889.kmb',format='kmb')
 n=len(cases);s=km.Simulator(batch_size=n,debug_print=False,counting_operations=True,seed=seed);s.use_same_registers_as(c)
 qs=km.array([km.q(i) for i in range(889)]);ms=km.array([km.b(i) for i in range(49140)])
 s.write_across_shots(qs,q);s.write_across_shots(ms,m);s.do(c)
 out=s.read_across_shots(qs);got=s.read_phase_flipped_across_shots();pvt=s.read_across_shots(km.array([km.b(i) for i in range(49140,49154)]))
 stat=s.operation_statistics()
 return dict(seed=seed,shots=n,data_errors=int((out[:840]^q[:840]).any(axis=0).sum()),ancilla_errors=int(out[840:].any(axis=0).sum()),phase_errors=int((got^p).sum()),mask_errors=int((s.read_across_shots(ms)^m).any(axis=0).sum()),private_errors=int(pvt.any(axis=0).sum()),mean_paid=int(stat.num_toffoli_like)/n,version=md.version('kickmix'),stats=dict(stat))
if __name__=='__main__':
 for i,s in enumerate((17,73)):
  rec=batch(s,i);print(json.dumps(rec),flush=True)
