from native_kmb import NativeKMB
from inv_guard import audit
from sym import State, mul, add, unknown, N
import re,json,hashlib
from pathlib import Path
import kickmix
P='compact36.kmb';assert hashlib.sha256(Path(P).read_bytes()).hexdigest()=='c7fbfac212cd998601fd70254e136e982a336b12158038b637e7e70b5990ca82';K=NativeKMB.read(P)
rows=str(kickmix.Circuit.from_file(P)).splitlines()[23:]
b,g,d,_,_=audit(K)
START,STOP=8735,11034
repeats=[8838,8920,9033,9177]+[9312,9448,9588,9728,9868,10008,10148,10288,10428,10568,10708,10848,10988]
def finds(i):
 _,l,r,t=rows[i].split()[:4]
 for j in range(i-1,max(0,i-120),-1):
  x=rows[j].split()
  if len(x)!=3 or x[:2]!=['HMR',t]:continue
  m=x[2]
  if rows[j+1] in (f'CZ {l} {r} if {m}',f'CZ {r} {l} if {m}'):
   return j,l,r,t,m
 return None
cand={r:finds(r) for r in repeats};assert all(x is not None for x in cand.values())
print(cand,flush=True)
# A single row may leave the PUSH stack open, so use an explicitly unchecked
# stepping copy only when locating release cuts. Final proof uses original State.
import inspect
ig=inspect.getsource(State.apply)
import textwrap,sym
exec(textwrap.dedent(ig).replace("    check(self.stack == [ONE], 'unclosed condition')","    return"),sym.__dict__)
step=sym.__dict__['apply']
S=State();S.apply(rows[:START]); entry=S.fork(); aims={};done={}; new=[]
for i in range(START,STOP):
 for r,(f,l,k,t,m) in cand.items():
  if i==f:aims[r]=S.q[int(t[1:])]
  if r<i and r not in done and len(S.stack)==1 and mul(S.q[int(l[1:])],S.q[int(k[1:])])==aims[r]:
   done[r]=i
 step(S,[rows[i]])
print('release',done,flush=True)
done[9033]=9049
done[9177]=9183
assert len(done)==17
assert b.AND(g[9155],g[9177])==0 and b.OR(g[9155],g[9177])==1
opts=[]
for r,(f,l,k,t,m) in cand.items():
 assert all('q9' not in x.split() for x in rows[f:done[r]])
 opts.append((f,r,done[r],l,k,t,m))
assert all(x[2]<=y[0] for x,y in zip(opts,opts[1:]))
edit=rows[START:STOP].copy()
for f,r,e,l,k,t,m in reversed(opts):
 if r==9033:
  clear=['CX q18 q30','CX q18 q25',f'HMR q9 {m}',f'CZ q30 q25 if {m}','CX q18 q25','CX q18 q30']
  edit[e-START:e-START]=clear
 elif r==9177:
  edit[r+1-START:r+1-START]=[f'HMR q9 {m}',f'CZ {l} {k} if {m}']
 else:
  edit[e-START:e-START]=[f'HMR q9 {m}',f'CZ {l} {k} if {m}']
 suffix=rows[r].partition(' if ')[2]
 edit[r-START]=f'CX q9 {t}'+(' if '+suffix if suffix else '')
 if r==9177:
   edit[9155-START:9155-START]=['PUSH_CONDITION if b582','CX q30 q18',f'HMR q9 {m}',f'CZ q18 q31 if {m}','CX q30 q18','POP_CONDITION']
 end=f+2+int(r==9033)
 edit[f-START:end-START]=[f'SWAP q9 {t}']
key='b'+str(max(map(int,re.findall(r'\bb(\d+)\b',' '.join(rows))))+1)
edit.insert(0,f'HMR q9 {key}')
A=entry.fork();C=entry.fork()
A.apply(rows[START:STOP],edited=True);C.apply(edit,edited=True)
assert A.q[9]==entry.q[9] and not C.q[9]
assert all(A.q[q]==C.q[q] for q in range(36) if q!=9)
diff=add(add(A.sign,C.sign),mul(A.q[9],unknown('coin_'+key))); print('DIFF', [(sorted(map(str,k)),v.bit_count()) for k,v in diff.items()],flush=True); assert not diff
assert A.rot==C.rot
live=set(re.findall(r'\bb\d+\b',' '.join(rows[STOP:])))
assert all(A.bits.get(x)==C.bits.get(x) for x in live)
# Independently validate the integer recovery identity on the compact parent.
import numpy as np
w=np.zeros(N,dtype=np.uint16)
for j,i in enumerate([35,16,34,21,18,1,27,7,9]):
 col=A.q[i]
 assert all(not m for m in col)
 v=col.get(frozenset(),0).to_bytes((N+7)//8,'little')
 w|=np.unpackbits(np.frombuffer(v,dtype=np.uint8),count=N,bitorder='little').astype(np.uint16)<<j
values=np.unique(w)
assert len(values)==191 and len(np.unique(w&255))==191
x=values&127; b0=values>>7&1;k0=128*x//(128+x);f=(k0+(b0^(k0&1)))>>1&1
assert np.array_equal(f,values>>8)
out={'recovery_words':191,'integer_recovery_mismatches':0,'window':[START,STOP],'proof_inputs':N,'all_coins':True,'all_other_data_wires_equal':True,'pending_sign':f'{key} * old_q9','gross_paid_saving':sum(b.prob(g[r]) for r in repeats),'ranges':opts}
Path('loan17.ops').write_text('\n'.join(edit)+'\n',encoding='utf-8')
Path('loan17.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out),flush=True)

