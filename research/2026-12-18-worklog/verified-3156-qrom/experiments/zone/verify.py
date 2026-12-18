from pathlib import Path
from itertools import product
from collections import Counter
duals=[0]
for x in [30,45,75,390,645]:duals+=[j^x for j in duals]
def dualid(row):
 rows=[j^row[0]for j in row[1:]]
 r=[]
 for v in duals[1:]:
  w=0
  for i,x in enumerate(rows):
   if v>>i&1:w^=x
  if not w:r.append(v)
 return tuple(sorted(r))
def parse(line):
 k=iter(map(int,line.split()));a,b,c=next(k),next(k),next(k)
 return a,b,c,[[next(k)for _ in range(next(k))]for j in range(9)]
tally=Counter()
for s in Path('w.txt').read_text().splitlines():
 a,b,c,opts=parse(s)
 assert (a,b,c)in [(0,7899,710),(1,7898,710)]
 for more in product(*opts):tally[dualid((a,b)+more)]+=1
assert sum(tally.values())==16896
print('conjugation data solutions by control rank',Counter({10-k:sum(n for h,n in tally.items() if (len(h)+1).bit_length()-1==k)for k in range(3)}))
print('rank<=8',[(h,n)for h,n in tally.items()if len(h)>=3])
assert set(h for h in tally if len(h)>=3)=={(120,771,891)}
rows=Path('sweep.log').read_text().splitlines()
assert len(rows)==2
for row in rows:assert dualid([0]+list(map(int,row.split()[3:13])))==(120,771,891)
print('perturbed topology',Path('sweep.err').read_text().splitlines()[-1])
