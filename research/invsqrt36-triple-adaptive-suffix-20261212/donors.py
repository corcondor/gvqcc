"""Two ordered signs sharing a conditional AND, including that AND's own erasure."""
from states import *
def freeprefix():
 f=free(mask(Z))
 return sorted(set(f+[mask(J)]),key=lambda k:(k.bit_count(),k))
def stats():
 f=freeprefix()
 entries=[]
 count=Counter()
 for m in f:
  for i in inds(m):
   p=m^1<<i
   if 1<<i in stat(p):continue
   count['first']+=1
   if 1<<i not in stat(p,3):continue
   count['cubic-first']+=1
   for j in inds(p):
    t=p^1<<j
    if 1<<j in stat(t):continue
    count['second']+=1
    if 1<<j not in stat(t,3):continue
    count['cubic-pair']+=1
    entries.append([m,i,j])
 print(count,Counter(m.bit_count() for m,i,j in entries))
 print('pair list',[(inds(m),i,j)for m,i,j in entries[:10]])
 return entries
if __name__=='__main__':
 entries=stats()
 Path('pairs.json').write_text(json.dumps(entries))
