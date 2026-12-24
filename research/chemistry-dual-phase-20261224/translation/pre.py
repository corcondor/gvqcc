from inner import *
from pathlib import Path
import json,sys,itertools
k=int(sys.argv[1]); S=Path(__file__).parent
tr=next(a for a in json.load(open(S.parent/'analysis/translate.json'))if a['bank']==k)
rho=tr['translation_by_row'];d=int(tr['dependence'],16)
words=[a^b for j,(a,b) in enumerate(zip(word(k),word(k-1))) if j%7<6]
rows=[[sum(((v>>(((r>>4)<<7)+((l^rho[r])<<4)+(r&15)))&1)<<j for j,v in enumerate(words)) for l in range(8)]for r in range(128)]
def tensor(u,t):return sum(t<<(30*i)for i in ids(u))
def eval_p(P,u):return [XX((p>>(30*i))&((1<<30)-1)for i in ids(u))for p in P]
data=[sum((v[0]^v[i+1])<<(30*i)for i in range(7)) for v in rows]
diffs=[x^data[0]for x in data]
def side(j):
 mask=((1<<60)-1)<<(30*j)
 sub=[x&~mask for x in diffs]+[1<<i for i in range(30*j,30*j+60)]
 return orth(sub,210)
Z67=side(5);Z45=side(3)
if __name__=='__main__':
 for L in (Z67,Z45):
  print(len(L))
  for x in L:print(*[eval_p([x],1<<j)[0]for j in range(7)])
