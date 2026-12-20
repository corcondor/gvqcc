"""Nested necessary tests. The first sample uses a larger radius than the final conclusion."""
from joint_bound import *
def decide(A,w,E,tol):
 remaining=set(range(51944));out=[]
 n=0
 for num,(budget,size) in enumerate(((150000000,1800),(125000000,2300),(125000000,16000))):
  stats=check(A,w,E,tol,budget,size,remaining)
  if num:assert len(stats)==len(remaining)
  else:n=len(stats);assert n==1330
  remaining={x[0]for x in stats if x[-1]=='open'}
  out.extend([[num,*t]for t in stats if t[-1]!='open'])
 assert len(out)==n and not remaining
 from collections import Counter
 print('all slices closed',Counter(y[-1]for y in out))
 Path('cone26.json').write_text(json.dumps(out))
if __name__=='__main__':decide(*load())
