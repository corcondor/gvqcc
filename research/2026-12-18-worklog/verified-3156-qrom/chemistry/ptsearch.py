from prep import *
import subprocess
def inputs(k):
 temp=Path(f'p{k}.in').read_text().splitlines()
 seen=set()
 for j in range(91,95):
  for z in Path(f'pt_{k}_{j}.out').read_text().splitlines():
   h=list(map(int,z.split()))
   n=h[0];a=[h[i]+(h[i+1]<<64) for i in [1,3,5]]
   inp=[f'2 21 {n}']+temp[1:7]
   Y=defaultdict(list)
   for y,u in zip(h[7::2],h[8::2]):Y[y].append(u)
   assert len(Y)==n
   for y,zz in Y.items():inp.append(' '.join(map(str,[y,len(zz)]+zz)))
   P=('\n'.join(inp)+'\n').encode()
   if P in seen:continue
   seen.add(P)
   yield n,j,a,P
def search(k,t,m,lo,hi,start=0,rep=1):
 seq=sorted(inputs(k),reverse=True)
 for turn in range(start,start+rep):
  for seed,(n,j,a,p)in enumerate(seq):
   if n<t:break
   if seed%250==0:print('progress',k,seed,n,turn,flush=True)
   r=subprocess.run(['./multipt',str(m),str(seed+turn*3000),'35',str(lo),str(hi)],input=p,capture_output=True)
   if r.returncode:print(r.stderr,flush=True);break
   if r.stdout:
    print('found',k,n,m,j,seed,len(r.stdout.splitlines()),r.stderr,flush=True)
    with open(f'psearch_{k}_{m}.jsonl','a')as f:
     for b in r.stdout.splitlines():f.write(json.dumps(dict(json.loads(b),ex=['pt',k,j,*a]))+'\n')
