"""Exact counts by number of fired products and by actual collisions."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from pathlib import Path
import csv
hist=Counter()
N=1<<17
for h in product((0,1),repeat=12):
 for coin,mult in [(1,15),(0,17)]:
  start=second=False;hits=0;total=0
  enroll=h[0] or h[1] or (h[2] and coin)
  ledger=0
  for i,q in enumerate(h):
   on=bool(q and enroll)
   if on:
    total+=1
    hits+=second
    ledger+=7-int(second)-(2 if not start and i!=11 else 1 if (start and i!=11 or not start) else 0)
   elif second or start:ledger+=1
   start,second=on and not start,on and start
  ledger+=bool(total)
  assert ledger==6*total+bool(total)-2*hits
  hist[total,hits,ledger]+=mult
assert sum(hist.values())==N
def avg(f):return F(sum(n*f(*x) for x,n in hist.items()),N)
with open('branch_costs.csv','w')as f:
 w=csv.writer(f);w.writerow(['CCZ_removed','pair_collisions','T_added','multiplicity_of_131072'])
 for x in sorted(hist):w.writerow([*x,hist[x]])
for name,f in [('removed',lambda m,c,t:m),('any',lambda m,c,t:m>0),('hits',lambda m,c,t:c),('with_hits',lambda m,c,t:c>0),('T added',lambda m,c,t:t),('fee',lambda m,c,t:9*(t-4*m))]:
 print(name,avg(f),float(avg(f)))
assert avg(lambda m,c,t:t)==F(975703,32768)
assert avg(lambda m,c,t:m)==F(2597,512)
