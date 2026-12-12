"""Joint 36Q demonstration. Original InvSqrt builder Syed Asad Ali."""
from pathlib import Path
import sys,json,itertools,random,hashlib
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'longadder'))
from long import EARLY,SHA,windows,segment_cost,NativeKMB,kickmix,sym,count
def add(S,x):
 if x in S:S.remove(x)
 else:S.add(x)
def pair(a,b):return tuple(sorted(set([a,b])))
def factor(P):
 S=P.copy();parts=[]
 while True:
  E=sorted(m for m in S if len(m)==2)
  if not E:break
  u,v=E[0]
  l=sorted(a^b^u for a,b in E if u in (a,b))
  r=sorted(a^b^v for a,b in E if v in (a,b))
  for a,b in itertools.product(l,r):add(S,pair(a,b))
  parts.append((l,r))
 return parts,sorted(S)
def split(P,order):
 P=P.copy();res=[];cost=0
 for u in order:
  if not any(u in m and len(m)==3 for m in P):continue
  group={m for m in P if u in m};P-=group
  Q={tuple(i for i in m if i!=u) for m in group}
  f,s=factor(Q);cost+=len(f)+1;res.append((u,f,s))
 assert max(map(len,P),default=0)<=2
 f,s=factor(P);cost+=len(f);res.append((-1,f,s))
 return cost,res
def materialize(schedule):
 out=[]
 def cx(a,b):return f'CX q{a} q{b}'
 def ccx(a,b,c):return f'CCX q{a} q{b} q{c}'
 for j,(u,F,S) in enumerate(schedule):
  t=7 if u>=0 else 10
  for a,b in F:
   pre=[cx(i,14) for i in a]+[cx(i,15) for i in b]
   out+=pre+[ccx(14,15,t)]+pre[::-1]
  for m in S:out.append(cx(m[0],t) if m else f'X q{t}')
  if u<0:continue
  coin=f'b{6101+j}'
  out+=[ccx(u,t,10),f'HMR q{t} {coin}',f'PUSH_CONDITION if {coin}']
  for a,b in F:
   pre=[cx(i,14) for i in a]+[cx(i,15) for i in b]
   out+=pre+['CZ q14 q15']+pre[::-1]
  for m in S:out.append(f'Z q{m[0]}' if m else 'NEG')
  out+=['POP_CONDITION']
 return out
def schedule(P,seed=41,N=100):
 rng=random.Random(seed)
 vars=sorted(set(sum([list(m) for m in P if len(m)==3],[])))
 best=split(P,vars)
 for j in range(N):
  rng.shuffle(vars)
  v=split(P,vars)
  if v[0]<best[0]:best=v
 return best
def source():
 data=json.loads((here.parent/'space'/'cubic.json').read_text())
 for c in data['cases']:
  if c['cut'] in (17075,17091):
   rec=c['checks'][0]
   assert rec['v']==(1<<10)+(1<<33) and not rec['failed_inputs']
   yield c['cut'],{tuple(m)for m in rec['terms'] if 10 not in m}
def improve(P,base):
 rng=random.Random(718)
 variables=sorted({q for m in P for q in m})
 # Change the affine basis, varying the order of extracting common factors.
 cost,plan=base
 order=[r[0] for r in plan[:-1]]
 order+=sorted(set(variables)-set(order))
 best=(cost,[],plan)
 for trial in range(6):
  R=P;seq=[];perm=order;score=cost
  for step in range(1300):
   Q=R.copy();T=list(seq);W=perm[:]
   if rng.randrange(3):
    a,b=rng.sample(variables,2)
    T.append(f'CX q{a} q{b}')
    for m in R:
     if b in m:add(Q,tuple(sorted((set(m)-{b})|{a})))
   else:
    i,j=rng.sample(range(len(perm)),2);W[i],W[j]=W[j],W[i]
   c,plan=split(Q,W)
   if c<score or (c==score and rng.random()<0.26):
    R,seq,perm,score=Q,T,W,c
    if (c,len(T))<(best[0],len(best[1])):best=c,T,plan
 return best
def run():
 assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
 orig=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()
 s=orig[23:];a=16415
 options=[]
 for b,P in source():
  cost,plan=schedule(P,N=300)
  options.append((cost,b,plan,P))
 original,b,plan,P=min(options)
 cost,pre,plan=improve(P,(original,plan))
 assert not any(('q10' in row.split() or 'q33' in row.split()) for row in s[a:b])
 out=['CX q10 q33','HMR q10 b6100']
 prev=a;W=[]
 for i,h,rows in windows(s):
  if i<a or h>b:continue
  assert i>=prev
  out+=s[prev:i]+[row.replace('q36','q10')for row in rows]
  W.append([i,h]);prev=h
 assert len(W)==4
 out+=s[prev:b]+pre+materialize(plan)+pre[::-1]+['Z q10 if b6100','CX q10 q33']
 r=s[:a]+out+s[b:]
 m=kickmix.Circuit('\n'.join(orig[:23]+r)+'\n')
 m.to_file('joint36.kmb',format='kmb')
 assert str(kickmix.Circuit.from_file('joint36.kmb')).splitlines()==orig[:23]+r
 A=sym.State();A.apply(s[:a]);C=A.fork()
 A.apply(s[a:b],True);C.apply(out,True)
 for v in (A,C):assert len(v.hmr)==len(set(v.hmr))
 qdiff=[j for j,y in enumerate(A.q)if y!=C.q[j]]
 bdiff={k for k in A.bits.keys()|C.bits.keys() if A.bits.get(k,{})!=C.bits.get(k,{})}
 live=sorted(bdiff.intersection(' '.join(s[b:]).split()))
 assert not live and not qdiff and A.sign==C.sign and A.stack==C.stack==[sym.ONE] and not A.rot and not C.rot
 st=count('joint36.kmb')
 st.update(parent_sha=SHA,parent_span=[a,b],windows=W,reaction_depth=m.reaction_depth(),options=[o[:2] for o in options],basis_change=pre,schedule=plan,credit=2.5,restoration_cost=cost,
           delta=st['mean_paid']-count(str(EARLY))['mean_paid'],status='RESEARCH_ONLY',
           check=dict(inputs=sym.N,ANF_sign_terms_different=len(sym.add(A.sign,C.sign)),wire_diff=qdiff,live_diff=live,status='PASS'))
 assert st['delta']==cost-2.5 and st['qubits']==36
 print(json.dumps(st,indent=1))
if __name__=='__main__':run()
