#!/usr/bin/env python3
"""Finance a temporary product loan with a nonzero but affinely reconstructible idle wire."""
from argparse import ArgumentParser
from pathlib import Path
import bisect,collections,hashlib,itertools,json
import numpy as np
from elide import PIN,fit
from trace_kmb import km,replay,N,rotations

def main(a):
 assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
 c=km.Circuit.from_file(str(a.parent));ls=str(c).splitlines(); d=c.num_qubits
 last=[[] for _ in range(d)]; cc={}; depth=0
 for i,l in enumerate(ls):
  op,*ar=l.split()
  if op=='PUSH_CONDITION':depth+=1
  if op=='POP_CONDITION':depth-=1
  q=[int(s[1:]) for s in ar if s.startswith('q')]
  for j in q:last[j].append(i)
  if op in ('CCZ','CCX') and not depth and 'if' not in ar:cc[i]=(op,q)
 xn=np.unique(np.r_[np.arange(1,6157),np.random.default_rng(917).integers(1,N+1,32768)])
 G=collections.defaultdict(list)
 caps={}
 def prep(i,q,st):
  if i not in cc:return
  op,(a,b,c)=cc[i];v=q[a]&q[b]
  if v.any():G[v.tobytes()].append(i)
  caps[i]=[x.copy() for x in q]+[st[-1].copy()]
 replay(c,ls,len(xn),31,[],set(),xs=xn,callback=prep)
 cache={}
 def form(i,r):
  k=(i,r)
  if k not in cache:
   v=caps[i]
   cache[k]=fit({j:x for j,x in enumerate(v) if j!=r and (cc[i][0]!="CCX" or j!=cc[i][1][-1])},v[r])
  return cache[k]
 J=[];n_pairs=0;n_idle=0
 for g in G.values():
  for i,j in itertools.combinations(g,2):
   if cc[i][0]!='CCX':continue
   n_pairs+=1
   for r in range(d):
    if bisect.bisect_left(last[r],i)!=bisect.bisect_right(last[r],j):continue
    n_idle+=1
    f=form(i,r);h=form(j,r)
    if f is not None and h is not None:J.append((i,j,r,f,h))
 print('pairs',n_pairs,'idle_intervals',n_idle,'affine_candidates',len(J),flush=True)
 tested=len(J)
 for seed in (-1,17,311,521):
  if not J:break
  E={};C={}
  for i,j,r,f,h in J:E.setdefault(i,[]).append((r,f));E.setdefault(j,[]).append((r,h))
  def check(i,q,st):
   if i not in E:return
   t=(q[cc[i][1][0]]&q[cc[i][1][1]]).tobytes()
   for r,f in E[i]:
    v=q[r].copy()
    for k,x in enumerate(list(q)+[st[-1]]):
     if f>>k&1:v^=x
    C[i,r,f]=(t,not v.any())
  replay(c,ls,N,seed,[],set(),callback=check)
  J=[(i,j,r,f,h) for i,j,r,f,h in J if C[i,r,f][1] and C[j,r,h][1] and C[i,r,f][0]==C[j,r,h][0]]
  print(seed,len(J),flush=True)
 a.out.mkdir(exist_ok=True,parents=True)
 rr=dict(parent=PIN,screen_inputs=len(xn),pair_count=n_pairs,idle_intervals=n_idle,sample_candidates=tested,exact_full_matches=J)
 selected=[]; used=set()
 for i,j,r,f,h in sorted(J,key=lambda t:(t[1]-t[0],sum(x.bit_count() for x in t[3:]))):
  segment=set(range(i,j+1))
  if not used&segment:selected.append((i,j,r,f,h));used.update(segment)
 if selected:
  front={};back={}
  for k,(i,j,r,f,h) in enumerate(selected):
   _,p=cc[i];op,(x,y,z)=cc[j];flags=c.num_bits+k
   def mix(v):
    return [f'CX q{q} q{r}' if q<d else f'X q{r}' for q in range(d+1) if v>>q&1]
   front[i]=mix(f)+[f'CX q{p[-1]} q{r}',ls[i],f'CX q{p[-1]} q{r}']
   back[j]=[f'{"CX" if op=="CCX" else "CZ"} q{r} q{z}',f'HMR q{r} b{flags}',f'CZ q{x} q{y} if b{flags}']+mix(h)
  new=[x for i,l in enumerate(ls) for x in front.get(i,back.get(i,[l]))]
  dst=a.out/'loan.kmb';v=km.Circuit('\n'.join(new)+'\n');v.to_file(dst,format='kmb')
  rr.update(emitted=selected,sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),checks={})
  for seed in (41,719):
   b,*_,S=replay(c,ls,N,seed,[],set());x,*_,R=replay(v,str(v).splitlines(),N,seed,[],set())
   rr['checks'][seed]=dict(phase_mismatch=int(np.count_nonzero(b!=x)),before=S,after=R)
 (a.out/'affine_loan.json').write_text(json.dumps(rr,indent=2)+'\n')
if __name__=='__main__':
 p=ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
