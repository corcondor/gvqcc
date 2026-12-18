"""Bank 5 cuts for fixed head and tail expressions. Uses only the Python standard library."""
import itertools,json,sys,collections
p=json.load(open(sys.argv[1]))
H=[(a>>17,b>>17)for a,b in p['head']]
T=[(a>>17,b>>17)for a,b,c in p['tail']]
N=len(H)
assert N==134 and len(T)==94 and all((a|b)<1<<i for i,(a,b) in enumerate(H))
M=(1<<N)-1
def rank(v):
 b={}
 for x in v:
  while x:
   i=x.bit_length()
   if i in b:x^=b[i]
   else:b[i]=x;break
 return len(b)
def projected(F):
 m=sum(1<<j for j in F)
 v=[x&~m for a,b in T if (a|b)&m for x in (a,b)]
 return rank(v),rank(v+[x&~m for j in F for x in H[j]])
succ=[sum(1<<j for j,(a,b) in enumerate(H)if (a|b)>>i&1)for i in range(N)]
def suffix(F):
 m=sum(1<<j for j in F)
 return all(not succ[i]&~m for i in F)
print('heads',N,'tails',len(T))
print('min_pair_union',min((a|b|c|d).bit_count()for (a,b),(c,d)in itertools.combinations(T,2)))
print('min_single_deletion_rank',min(rank([x for j,t in enumerate(T)if j!=i for x in t])for i in range(len(T))))
for k in [1,2,3]:
 d=collections.Counter(projected(F) for F in itertools.combinations(range(N),k) if suffix(F))
 print('done',N-k,'suffix_sets',sum(d.values()),'minimum_tail',min(x for x,y in d),'minimum_joint',min(y for x,y in d))
 if k==3:assert d=={(131,131):5456}
for order in [list(range(N)),[i for i in range(N)if i not in (103,109)]+[109,103]]:
 trace=[]
 for n in range(N):
  F=order[n:]
  assert suffix(F)
  t,j=projected(F)
  trace.append((n,t,j,46+j+1))
 print('last_3',order[-3:],'cuts',trace[-3:],'peak',max(row[3]for row in trace))
