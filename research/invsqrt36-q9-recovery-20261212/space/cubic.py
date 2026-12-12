"""Test all nonzero directions of a selected 3D space against cubic recovery."""
from transport import *
import tempfile,itertools,subprocess,concurrent.futures,os
CASES={t:[1<<24,1<<31,1<<7]for t in (9454,9829,9954,10704,11014,11489,12148,12565,13231,13243)}
CASES.update({t:[1<<22,(1<<31)|(1<<17)|(1<<28),(1<<31)|(1<<13)|(1<<17)|(1<<28)] for t in (13987,14001,14013)})
EXTRA={t:[1<<22,(1<<31)|(1<<17)|(1<<28),(1<<31)|(1<<13)|(1<<17)|(1<<28)] for t in (9829,9954,10704,11014,11489,12148,12565,13231,13243)}
CASES.update({t:[1<<10,(1<<28)|(1<<2)|(1<<29),1<<33]for t in (16681,16783,16918,17075,17091)})
def generate():
 for t in CASES:
  X.apply(s[X.clock:t])
  assert not any(any(v) for v in X.q)
  yield t,[v.get(frozenset(),0)for v in X.q]
def run(job):
 t,q=job;A={};Y=[];rels=[]
 insert(sym.ALL,A)
 for i,y in enumerate(q):
  r=insert(y,A,1<<i)
  if r is None:Y.append(i)
  else:rels.append(r)
 cols=[()] + [m for j in (1,2,3) for m in itertools.combinations(Y,j)]
 def mon(m):
  z=sym.ALL
  for i in m:z&=q[i]
  return z
 inp=str(len(cols)).encode()+b'\n'+b''.join(mon(m).to_bytes(1024,'little')for m in cols)
 r=subprocess.check_output([exe],input=inp)
 w=((len(cols)+63)//64)*8
 assert len(r)%w==0
 words=[int.from_bytes(r[a:a+w],'little')for a in range(0,len(r),w)]
 checks=[];status=[]
 test=span(CASES[t])[1:]+EXTRA.get(t,[])
 for v in test:
  D={}
  if any((m&v).bit_count()%2 for m in rels):status.append('affine');continue
  diff=[]
  for m in cols:
   z=0
   for c in range(1,1<<len(m)):
    if all(v>>m[i]&1 for i in positions(c)):
     support=[a for i,a in enumerate(m) if not(c>>i&1)]
     idx=(37+support[0]*36+support[1] if len(support)==2 else 1+support[0] if support else 0)
     z ^= 1<<idx
   diff.append(z)
  for m in words:
   insert(xorrows(diff,m),D,m)
   if 1 in D:break
  status.append('candidate' if 1 in D else 'excluded')
  if 1 in D:
   terms=[cols[j] for j in positions(D[1][1])]
   assert xorrows(diff,D[1][1])==1
   assert not xorrows([mon(m)for m in cols],D[1][1])
   checks.append(dict(v=v,terms=terms))
 print('cut',t,len(Y),len(words),status,file=sys.stderr,flush=True)
 return dict(cut=t,basis=CASES[t],dimension=len(Y),monomials=len(cols),relations=len(words),directions=test,status=status,checks=checks)
if __name__=='__main__':
 with tempfile.TemporaryDirectory() as tmp:
  exe=str(Path(tmp)/'kernel')
  subprocess.run(['g++','-std=c++17','-O3','-march=native',str(Path(__file__).with_name('kernel.cpp')),'-o',exe],check=True)
  data=list(generate())
  with concurrent.futures.ThreadPoolExecutor(max_workers=int(os.environ.get('WORKERS','4'))) as pool:records=list(pool.map(run,data))
 sym.N=3133452;sym.ALL=(1<<sym.N)-1;sym.ONE=sym.scalar(sym.ALL)
 state=sym.State()
 for rec in records:
  if not rec['checks']:continue
  state.apply(s[state.clock:rec['cut']])
  assert not any(any(v) for v in state.q)
  for item in rec['checks']:
   rem=0
   for mon in item['terms']:
    val=sym.ALL
    for i in mon:val&=state.q[i].get(frozenset(),0)
    rem^=val
   item['failed_inputs']=rem.bit_count()
   item['first_failure']=(rem&-rem).bit_length() if rem else None
 print(json.dumps(dict(sha256=SHA,sample=n,cases=records),indent=1))
