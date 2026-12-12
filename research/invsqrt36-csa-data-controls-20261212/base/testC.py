from topo import *
import subprocess
H=[[51,771],[51,102],[771,102],[771,30]]
for k in [4,5]:
 q,D=table(lanes[k])
 src=''.join(' '.join(map(str,[x.index(i)for i in x+y]))+'\n' for x,y in D)
 src+=str(len(H))+'\n'+''.join(' '.join(map(str,h+[0,0]))+'\n'for h in H)
 r=subprocess.run(['./spaces'],input=src,text=True,capture_output=True,check=True)
 print(k,r.stderr.strip(),r.stdout,flush=True)
