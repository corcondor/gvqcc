"""Stress search over legal weight-35 supports for a joint scalar-pivot failure."""
from large_guard import *
def search():
 rng=np.random.default_rng(54761212)
 for batch in range(260):
  n=16384;xs=rng.integers(1,4096,(35,n))
  for j in range(1,35):
   while True:
    bad=(xs[:j]==xs[j]).any(axis=0)
    if not bad.any():break
    xs[j,bad]=rng.integers(1,4096,int(bad.sum()))
  p=np.zeros((36,n),np.int32);p[0]=1
  for j in range(35):
   p[j+1]=1
   q=m(p[:j+1],xs[j]);q[1:]^=p[:j];p[:j+1]=q
  idx=np.arange(n)
  for shift in (0,31,4):
   idx=idx[guard(p[:,idx],shift)!=0]
   if not len(idx):break
  for i in idx:
   statuses=[chart(tr(p[:,i].tolist(),a)) if a else chart(p[:,i].tolist()) for a in (0,31,4)]
   if all(not ok and k<16 for ok,k,reason in statuses):
    assert gf.poly(xs[:,i].tolist())==p[:,i].tolist()
    result=dict(seed=54761212,batch=batch,index=int(i),statuses=statuses,roots=xs[:,i].tolist())
    print(result);Path(__file__).with_name('counter.json').write_text(json.dumps(result,indent=2));return
  if batch%40==0:print('searched',(batch+1)*n,flush=True)
 print('no joint witness')
if __name__=='__main__':search()
