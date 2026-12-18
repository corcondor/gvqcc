from ds import *
import subprocess
def planes(X):
 if X[0].bit_length()!=95:
  idx=list({sum((v>>j&1)<<a for a,v in enumerate(X[:8])):j for j in range(383)}.values())
  X=[sum(((x>>j)&1)<<i for i,j in enumerate(idx))for x in X]
 assert len(bs(X))==17 and X[0].bit_length()==95
 res=subprocess.run(['./planes'],input=''.join(f'{x&((1<<64)-1)} {x>>64}\n'for x in X),capture_output=True,text=True,check=True)
 for t in res.stdout.splitlines():yield tuple(map(int,t.split()))
if __name__=='__main__':
 for i in (0,1,3):
  X,_,_=pickle.load(open('opt%d.p'%i,'rb'))
  with open(f'P{i}.txt','w')as f:
   for a,b,c in planes(X):print(a,b,c,file=f)
