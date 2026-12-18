from cols import *
from collections import Counter
allG=[int(x)for l in open('required.txt')for x in l.split()[1:]]
H1=[int(x)for l in open('slope.txt')for x in l.split()[1:]]
G=list(x for x,m in reduction(allG)[0].values())
proj=reduction(inputs+G)[0]
def index(x):return solve(proj,x)>>6
perm=[ev(i,G) for i in range(8192)]
with open('req.h','w')as f:
 print('constexpr u g13[]={'+','.join(str(x)+'u'for x in G)+'};',file=f)
R=set()
for line in open('required.txt'):
 n,*v=map(int,line.split())
 if n==3: R.add(tuple(sorted(index(ev(i,v))for i in range(1,8))))
 if n==2:
  for x in H1:R.add(tuple(sorted(index(ev(i,v+[x]))for i in range(1,8))))
print(len(R),len(set(x for v in R for x in v)))
with open('req.in','w')as f:
 for r in sorted(R):print(*r,file=f)
