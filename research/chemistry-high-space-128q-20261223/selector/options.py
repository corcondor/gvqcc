import subprocess, json, os,sys
sys.argv[1:]=[os.environ['ANGLE_PARENT']]
from solve import Bank, C, apply, ids,M,rank
S=json.load(open('results.json'))
for k,p in S.items():
 b=Bank(int(k))
 P=[1<<(17+i) for i in b.cls['m23']]
 X=[sum(1<<(17+i) for i in choice)for choice in p['relaxed']['free']]
 masks=P+X
 assert len(masks) < 32 and rank(masks) == len(masks)
 L=[b.ev(x)for x in masks]
 Q=[b.ev(x^y)^L[i]^L[j]for i,x in enumerate(masks)for j,y in enumerate(masks[:i])]
 payload=[len(masks),len(b.T)]+Q
 for t in b.T:
  u=t^(1<<(17+b.sel));z=b.ev(u)
  payload+=[z^b.ev(t)]+[b.ev(u^x)^z for x in masks]
 rows=subprocess.check_output(['./enum'],input=' '.join(map(str,payload)).encode()).decode().splitlines()
 opts=[[apply(masks,int(v))for v in s.split()]for s in rows]
 assert [len(o)for o in opts]==p['relaxed']['counts'][-1]
 for t,o in zip(b.T,opts):
  assert all(b.ev(t^v^(1<<(17+b.sel)))==b.ev(t) for v in o)
 print(k,sum(map(len,opts)),flush=True)
 open('opt'+k+'.json','w').write(json.dumps(opts))
