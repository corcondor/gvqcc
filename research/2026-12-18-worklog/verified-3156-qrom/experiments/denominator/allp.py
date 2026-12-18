from life import *
import subprocess
for n,g in enumerate(gs):
 V=inst(g)
 idx=[z.index(next(w for w in z if (w>>7&63)+((w>>2&1)<<6)==k))for k,y,c in truth]
 R=[sum(((x>>j)&1)<<i for i,j in enumerate(idx))for x in V]
 assert rank(R)==17
 with open('p%d'%n,'w')as f:
  subprocess.run(['./planes'],input=''.join(f'{x&((1<<64)-1)} {x>>64}\n'for x in R),stdout=f,text=True,check=True)
