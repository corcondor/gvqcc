from lift import *
from dfthcsos import verify
w,T=data('cbopt')
plans={z['bank']:z for z in json.loads(Path('cross/swaps.json').read_text())}
p=verify.load_inputs('cbopt/submission.npz')
edges=np.load('cbopt/submission.npz')['tree_edges']
def score(x):
 m=verify.evaluate_words(p,x,edges,7)
 return dict(**m,passed=bool(verify.passes_accuracy(m)))
out=[];total=w.copy()
for g in json.loads(Path('cross/row88.json').read_text()):
 x=w.copy()
 for a,i,v,y in g['edits']:
  assert x[a,i]==v and total[a,i]==v
  total[a,i]=x[a,i]=y
 report=dict(group=g['group'],words=len(g['edits']),phys=score(x),lifts=[])
 for key,m in g['banks'].items():
  k=int(key);z=plans[k]
  v=int(m['controls'],16)
  z['high']=[hex(int(a,16)^(((v>>j)&1)<<2))for j,a in enumerate(z['high'])]
  meta,R,G,U=T[k];lo=meta['ordinary']
  val=x[:,5*k:5*k+5]^x[:,5*k-5:5*k]
  y=[sum(int(b)<<(11+7*i)for i,b in enumerate(t))for t in val]
  for h in range(1,76):
   Y=sum((y[h*16+c]^y[c]^y[h*16]^y[0])<<(46*j)for j,c in enumerate(lo[1:]))
   D=[tensor(l,s)for a,b,s in z['low_output']for l in (a,b)]
   assert Y==comb(D,sum(((int(t,16)>>(h-1))&1)<<j for j,t in enumerate(z['high'])))
  changes=[(a,(v^y)<<(11+7*(i%5)))for a,i,v,y in g['edits']if i//5 in (k,k-1)]
  report['lifts'].append(lift(T[k],z,changes))
 print(report,flush=True);out.append(report)
out.append(dict(combined_physics=score(total)))
Path('cross/check88.json').write_text(json.dumps(out,indent=1,default=float))
