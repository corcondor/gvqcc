"""Full 128-by-8 rows in the PR #702 coordinates."""
from inner import *
import json

def audit(k):
 old=word(k-1);new=word(k)
 y=[a^b for j,(a,b) in enumerate(zip(old,new)) if j%7<6]
 feat=[]
 for r in range(128):
  a=((r>>4)<<7)|(r&15)
  feat.append(sum((((f>>(a+16*l))^(f>>a))&1)<<(7*j+l-1) for j,f in enumerate(y) for l in range(1,8)))
 A=[f^feat[0] for f in feat[1:]]
 info=dict(bank=k,n_full=len(feat),n_features=210,affine_dimension=rank(A),augmented_rank=rank([1|(f<<1) for f in feat]))
 assert info['augmented_rank']==128
 return info
if __name__=='__main__':
 print(json.dumps([audit(k) for k in [1,5,7,11]],indent=2))
