from h129_obstruction import *
from rebuild import preparekill
import json
def complete(L,S):
 B=bs(L);return L+[x for x in S if add(B,x)[0]]
def get(src):
 d=json.load(open(src));k=d['bank']
 U,C,P,X,Y,D=extract(d)
 F=[M]+addresses+[word(k)[i]^word(k)[i-1] for i in range(6,35,7)]
 V=[a|(b<<N) for a,b in zip(Y,X)]
 O=d['ord_full']
 return d,U,C,P,F,V,O
def audit(src='aft/target.json'):
 d,U,C,P,F,V,O=get(src);k=d['bank']
 W=O[54:]
 def test(F,G,V=[]):
  A=[v*((1<<N)+1)for v in F]+V
  S=[v*((1<<N)+1)for v in G]+V
  Z,steps=close(A,S)
  return steps
 print('G',test(F,U,V))
 p1=sum(1<<a for j in ids(d['p1_199'])for a in d['rows'][j].values())
 for a in (35,45,48,50,51,52,53,54):
  G=complete(F,[x for j in O[a:]for x in C[j]])
  print(a,len(G),rank(G+[p1]),test(F,G,V),test(F,G+[p1],V))
if __name__=='__main__':
 audit();audit('d914/base/certs/optimized7.json')
