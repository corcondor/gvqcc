from prep import *
import subprocess
def inputs(k):
 sols=json.loads(Path(f'alt_{k}.json').read_text())
 temp=Path(f'p{k}.in').read_text().splitlines()
 for i,(n,t,L,A,w,k0) in enumerate(sols):
  inp=[f'2 21 {n}']+temp[1:7]
  Y=defaultdict(list)
  for b in ids(k0):
   y,z,u=A[b];Y[y].append(z)
  assert len(Y)==n
  for y,zz in Y.items():inp.append(' '.join(map(str,[y,len(zz)]+zz)))
  yield n,i,t,('\n'.join(inp)+'\n').encode()
def search(k,t,m,lo,hi,start=0,rep=1):
 seq=sorted(inputs(k),reverse=True)
 for turn in range(start,start+rep):
  for seed,(n,i,a,p)in enumerate(seq):
   if n<t:break
   if seed%100==0:print('progress',k,seed,n,turn,flush=True)
   r=subprocess.run(['./multi',str(m),str(seed+turn*3000),'35',str(lo),str(hi)],input=p,capture_output=True)
   if r.returncode:print(r.stderr,flush=True);break
   if r.stdout:
    print('found',k,n,m,i,seed,len(r.stdout.splitlines()),r.stderr,flush=True)
    with open(f'asearch_{k}_{m}.jsonl','a')as f:
     for b in r.stdout.splitlines():f.write(json.dumps(dict(json.loads(b),ex=a,idx=i))+'\n')
