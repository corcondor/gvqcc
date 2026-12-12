from topo import *
import subprocess,sys
for k in [4,5]:
 q,D=table(lanes[k])
 src=''.join(' '.join(map(str,[x.index(i)for i in x+y]))+'\n' for x,y in D)
 proc=subprocess.Popen([sys.argv[1]],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
 proc.stdin.write(src);proc.stdin.close()
 for line in proc.stdout:
  r=json.loads(line)
  for i,(x,y)in enumerate(D):assert apply(x,r['edges'],r['words'][i])==y
  for h in r['masks']:assert not reduce(xor,(r['words'][i] for i in inds(h)),0)
  print(json.dumps(dict(lane=k,q=q,**r)),flush=True)
 assert not proc.wait()
