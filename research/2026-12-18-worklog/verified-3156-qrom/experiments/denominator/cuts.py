from cols import *
ys={k:(y&7)+((y>>1)&8)for k,y,c in truth}
s=[]
for a in range(1,128):
 for b in range(a+1,128):
  if a^b<b:continue
  classes={}
  for k,y in ys.items():
   v=min(k,k^a,k^b,k^a^b)
   classes.setdefault(v,set()).add(y)
  score=sum(max(0,len(v)-2)for v in classes.values())
  s.append((score,a,b,len(classes)))
from collections import Counter
print(Counter(x[0]for x in s));print(sorted(s)[:20])
