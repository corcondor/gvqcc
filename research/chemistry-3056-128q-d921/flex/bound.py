"""Check forced subspaces even when successive gates reuse mixed controls."""
from first import *
import json
from pathlib import Path
def prove(k,folder="results"):
 L=json.load(open(f'{folder}/a{k}.json'))
 extra=json.load(open(f'{folder}/b{k}.json'))
 layers=L+extra
 rec=json.load(open(f'{folder}/l{k}.json')) if k in BANKS else []
 assert rec==[dict(src=v['src'],target=m,lift=None)for v in layers for m,t in v['live']]
 origins=set()
 for v in L:
  for m,t in v['live']:
   assert t and (set(m)-{v['i']})
   origins.update(set(m)-{v['i']})
 if k in BANKS:
  H,P,T,V,E,R,C,LL,X=ext(k)
  D=read(k)[4];F=H[:17]
  ref=next(x for x in json.load(open('d914/results/liftproof.json')) if x['bank']==k)
  rigid=set(ref['rigid']);O=plane_data(k)
 else:
  d,H,P,V,D,O,profile=data(k)
  F=[M]+addresses
  if k:F+=[word(k)[i]^word(k)[i-1] for i in range(6,35,7)]
  else:D=D+word(0)
  ref=next(x for x in json.load(open('d914/results/heavy.json')) if x['bank']==k)
  assert not ref['other'] and not ref['recombined']
  rigid=set(range(len(O)))
 assert sorted(v['i']for v in L)==[i for i,t in enumerate(O)if any(t)]
 assert rank(F)==len(F)
 assert rank(H+F)==rank(H)
 assert set(listall(O)[0])=={sum(1<<i for i in v['src'])for v in layers}
 assert len(layers)==len(listall(O)[0])
 for v in extra:
  for m,t in v['live']: assert set(m)<=set(v['src'])
 
 W=F+D+[a for i in sorted(rigid-origins)for a in (*V[i],P[i])]
 assert rank(W+H+P)==rank(H+P)
 J=len(L)
 assert rank([sum(x<<(128*j)for j,x in enumerate(t))for t in O])==J
 for v in L:
  i=v['i']
  assert v['rank']==rank(O[i])
  for m,t in v['live']:assert all(any(O[j])for j in m)
 B=rank(W);p=B-len(F);steps=[]
 if k in (1,5,7,11):
  assert B==229
  L0,steps=close(F,W)
  assert rank(L0)<B
  Q=[a&b for i,a in enumerate(L0)for b in L0[:i+1]]
  assert rank(Q)+B-rank(Q+W)==rank(L0)
  p+=1
 return dict(bank=k,extra=len(extra),extra_projected=sum(v["projected"]for v in extra),extra_groups=sum(v["classes"]for v in extra),extra_edges=sum(len(v["live"])for v in extra),profiles=sum(len(t) for v in layers for m,t in v["live"]),dim=rank(H+P),images=J,projected=sum(v['projected'] for v in L),classes=sum(v['classes']for v in L),pairs=sum(len(v['live'])for v in L),outputs=sorted(origins),rigid_lost=sorted(origins&rigid),forced=B,closure=steps,bound=p)
if __name__=='__main__':
 L=[prove(k)for k in range(15)]
 for x in L:print(*x.values())
 print({key:sum(x[key]for x in L)for key in ['extra','extra_projected','extra_groups','extra_edges','profiles','images','projected','classes','pairs','bound']})
 Path('results/bound.json').write_text(json.dumps(L,indent=2))
