from lowrank import *
import subprocess
W=[tuple(w)for i in [2,3]for w in read('low'+str(i))if not rem(basis(w)[0],norm(flags(E[23])))]
H=[null(w)+[0]*(len(w)-6)for w in W]
print('candidates',len(W),flush=True)
out=[];Y=[]
for k in [4,5]:
 q,D=table(lanes[k]);src=''.join(' '.join(map(str,[x.index(i)for i in x+y]))+'\n' for x,y in D)
 src+=str(len(H))+'\n'+''.join(' '.join(map(str,h))+'\n'for h in H)
 r=subprocess.run(['./spaces'],input=src,text=True,capture_output=True,check=True)
 print(k,r.stderr.strip());V1=[]
 for line in r.stdout.splitlines():
  a=json.loads(line);j=H.index(a['masks'])
  for i,(x,y)in enumerate(D):assert apply(x,a['edges'],a['words'][i])==y
  for h in a['masks']:assert not reduce(xor,(a['words'][i] for i in inds(h)),0)
  V1.append(j);out.append(dict(index=j,basis=W[j],lane=k,q=q,**a))
 Y.append(set(V1))
print('both',sorted(Y[0]&Y[1]),'two products',[j for j in Y[0]&Y[1]if len(W[j])==6])
Path('spaces.json').write_text(json.dumps(out))
