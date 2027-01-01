"""Check the unrestricted high rows and both sets of rank certificates."""
from proof import *
w,T=data('cbopt')
for plan in json.loads(Path('cross/swaps.json').read_text()):
 k=plan['bank']
 meta,R,G,U=T[k]
 lo=meta['ordinary']
 assert len(lo)==13 and lo[0]==0
 assert all(not pack(rect(a),lo) for x,y,s in G for a in (x,y))
 d=w[:,5*k:5*k+5]^w[:,5*k-5:5*k]
 words=[sum(int(x)<<(11+7*i) for i,x in enumerate(row)) for row in d]
 # Form Y directly from the prescribed word table with two different origins.
 for base in (0,5):
  cols=[tensor(l,s) for a,b,s in plan['low_output']for l in (a,b)]
  def coeff(h):
   if not h:return 0
   return sum(((int(v,16)>>(h-1))&1)<<j for j,v in enumerate(plan['high']))
  for h in range(base+1,76):
   y=sum((words[16*h+c]^words[16*h]^words[16*base+c]^words[16*base])<<(46*j) for j,c in enumerate(lo[1:]))
   assert y==comb(cols,coeff(base)^coeff(h))
for label in ['proof','outside']:
 for rec in json.loads(Path('cross/'+label+'.json').read_text()):
  k=rec['bank'];proposed=rec.pop('extensions',[])
  assert rec==proof(k,T[k],[tensor(l,s)for l,s in proposed])
print('Verified both reference rows and all 20 lower bound certificates.')
