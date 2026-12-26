from pre import *
import os,subprocess,random
os.environ["OMP_NUM_THREADS"]="1"
pth=S/f'fold{k}.json'
obj=json.load(open(pth))
d0=json.load(open(S.parents[1]/f'chemistry-h131-128q-20261224/solver/certs/angle_k_{k}_replay.json',encoding='utf-8-sig'))
arr=[{int(i):j for i,j in r.items()}for r in d0['rows']]
assert len(arr)==227
P0=[x for x in d0['U81_199']if x&((1<<128)-1)][:tr['initial_high_columns']]
P=P0+[int(x,16)for x in tr['translation_masks']]
c=[int(x,16)for x in obj['constant_high']]
u=[int(x,16)for x in obj['high_vu']]
h=u[1::2];v=u[::2]
g=obj['gates'];cl=int(obj['constant_low'],16)
E=[XX(h[i] for i,(a,b,t) in enumerate(g) if b&1 and t>>j&1) for j in range(30)]
def evalrow(x):
 return [sum(((v&x).bit_count()&1)<<j for j,v in enumerate(W))for W in (h,v,c)]
def show(x):
 a,b,y=evalrow(x);mm=(1<<64)-1
 return f'{a&mm:x} {a>>64:x} {b&mm:x} {b>>64:x} {y:x}'
def run(i):
 row=arr[i]
 a=row[0]
 mm=(1<<128)-1
 Z=[v&mm for v in P]; Y=[(v>>i)&1 for v in P]
 if 1 in row:
  Z+=E
  Y.extend(((w>>a)^(w>>row[1])^(cl>>j))&1 for j,w in enumerate(words))
 # Gauge fix the dependent row.
 Z.append(d&-d);Y.append(0)
 B=bs([sum((v>>i&1)<<j for j,v in enumerate(Z))for i in range(128)])
 r,x=red(B,sum(y<<j for j,y in enumerate(Y)))
 assert not r
 K=orth(Z,128)
 target=sum(((w>>a)&1)<<j for j,w in enumerate(words))
 rng=random.Random(3281+i)
 for t in range(20):
  rng.shuffle(K)
  j=K[:31]
  base=x^apply(K,rng.getrandbits(len(K)))
  inp=f'{len(j)} 0 1 1\n{target:x} {show(base)}\n'+' '.join(f'{t:x}' for _,_,t in g)+'\n'+'\n'.join(map(show,j))+'\n'
  p=subprocess.run([str(S/'row')],input=inp,text=True,capture_output=True)
  if p.returncode==0:
   mask=base^apply(j,int(p.stdout.split()[0],16))
   assert all(((mask&u).bit_count()&1)==y for u,y in zip(Z,Y))
   return mask
 raise Exception(i)
X=[]
for i in range(128,227):
 X.append(hex(run(i)))
 if len(X)%10==0: print(k,len(X),flush=True)
 (S/f'lift{k}.json').write_text(json.dumps(X))
