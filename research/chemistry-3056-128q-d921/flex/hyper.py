from sink import *
from rebuild import preparekill
def pool(k,h,i):
 U,P,O=data(k,h);d=len(U);p=1<<i
 need=[1<<j for j in range(17)]+[x for a,b in O if (a|b)&p for x in (a,b)]+list(P[i-17])+[p]
 XX=orth(need,d)
 print('hyper',k,i,len(XX),flush=True)
 for z in range(1,1<<len(XX)):
  t=apply(XX,z);f=t.bit_length()-1
  ys=[(1<<j)^(((t>>j)&1)<<f) for j in range(d)if j!=f and j!=i]
  X=[apply(U,s) for s in ys];Y=X+[U[i]]
  try:
   preparekill(X+[U[f]],len(X))
   m,g=preparekill(Y,17)
  except AssertionError:continue
  print('found',k,i,hex(t),sum(map(len,g)),flush=True)
  Path(f'results/hyper{k}.json').write_text(json.dumps(dict(k=k,i=i,h=h,t=t)))
  return True
 print('exhausted',k,flush=True)
if __name__=='__main__':
 k=int(sys.argv[1]);h=128 if k==5 else 127
 pool(k,h,h+3)
