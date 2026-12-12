from high import *
import subprocess
def normData(D,C):
 return [([w^(c if w&-c else 0)for w in x],[w^(c if w&-c else 0)for w in y])for c,(x,y)in zip(C,D)]
def run():
 t,I,Q,C=cuts()
 for k in (4,5):
  q,D=data(t,I,Q,C,k);D=normData(D,C)
  src=''.join(' '.join(map(str,[x.index(i)for i in x+y]))+'\n' for x,y in D)
  subprocess.run(['./raw'],input=src,text=True,stdout=open('raw'+str(k)+'.txt','w'),check=True)
run()
