from cases import *
import sym, kickmix,numpy as np
def get():
 rows=str(kickmix.Circuit.from_file('flex36.kmb')).splitlines()[23:];s=sym.State();s.apply(rows[:18961]);e=s.fork();e.apply(rows[18961:19386],True)
 def project(state):
  return [np.unpackbits(np.frombuffer(state.q[i].get(frozenset(),0).to_bytes((sym.N+7)//8,'little'),dtype=np.uint8),bitorder='little')[:sym.N] for i in range(36)]
 a=project(s);b=project(e)
 keys=sum(a[i].astype(np.int32)<<j for j,i in enumerate(lt.INPUT[1:]))
 vals,uid,counts=np.unique(keys,return_index=True,return_counts=True)
 v=np.asarray([x[1]for x in data]);idmap=np.empty(2048,dtype=np.uint16);idmap[v]=np.arange(768);idx=idmap[keys];sample=uid[np.searchsorted(vals,v)]
 print('keys',len(vals),counts.min(),counts.max(),flush=True)
 ext=[]
 for i in sorted(set(range(36))-set(lt.PHYS)):
  u=a[i];print(i,'nterms',len(s.q[i]),u.sum(),np.sum(u[sample[idx]]!=u),'unchanged',s.q[i]==e.q[i])
  ext.append(u)
 code=sum(u.astype(np.uint32)<<i for i,u in enumerate(ext))
 pair=np.unique(code*768+idx)
 count=np.bincount(pair//768);print("max shared classes",count.max(),np.argmax(count))
 W=np.stack(ext);w=W[:,sample];d=W^w[:,idx]
 live=np.bitwise_or.reduce(d,axis=1)
 active=np.flatnonzero(live);print('active',active)
 del W
 Z=np.zeros(len(d[0]),np.uint32)
 for t in active:Z|=d[t].astype(np.uint32)<<int(t)
 vals=np.unique(Z);N=[]
 for j in range(16):
  a1=sum(int(x>>j&1)<<i for i,x in enumerate(vals));N.append(a1)
 print('diff rank',len(trim(N)),'free',basis(N)[1])
if __name__=='__main__':get()
