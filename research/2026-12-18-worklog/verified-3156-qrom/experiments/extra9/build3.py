from ds import *
out=set();pre=[]
for i in [0,1,3]:
 X,O,CA=pickle.load(open('opt%d.p'%i,'rb'))
 ix=list({sum((v>>j&1)<<a for a,v in enumerate(X[:8])):j for j in range(383)}.values())
 cp=lambda v:sum(((v>>n)&1)<<l for l,n in enumerate(ix))
 Y=list(map(cp,X))
 P=[tuple(map(int,l.split()))for l in open(f'P{i}.txt')]
 V={frozenset([0])}
 for l in range(3):
  U=set()
  for s in V:
   for a,b,c in P:
    if a>>8 in s and b>>8 in s and c>>8 not in s:U.add(s.union([t^(c>>8)for t in s]))
  V=U
 for s in V:
  prev=cn([t<<8 for t in s])
  T=Y[:8]+[ev(u,Y)for u in prev]+Y[13:]
  H=cn(T[:11])
  if H in out:continue
  out.add(H);pre.append((i,prev))
  open('tri%d'%(len(pre)-1),'w').write(' '.join('%d %d'%(z&((1<<64)-1),z>>64)for z in T))
print(len(pre),pre)
json.dump(pre,open('pre3.json','w'))
