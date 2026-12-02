from itertools import permutations,product
from functools import lru_cache
def mat(k):return [[(k,True),(k-1,k>1)],[(k-1,k>1),(k-2,k>2)]]
def combine(*ts):
 z=set()
 for t in ts:z.symmetric_difference_update(t)
 return z
def cost(A,B):
 if not A or not B or not any(x[1] for x in A) or not any(x[1] for x in B):return 0
 def degree(T):
  w=min(x[2] for x in T)
  return max(x[0]+2*(x[2]-w) for x in T)
 return degree(A)+degree(B)+1
def matrices(l,r,side):
 A=[[{(d,v,int(side==0 and j==1),(0,i,j))} if d>=0 else set() for j,(d,v) in enumerate(row)] for i,row in enumerate(mat(r))]
 B=[[{(d,v,int(side==1 and i==1),(1,i,j))} if d>=0 else set() for j,(d,v) in enumerate(row)] for i,row in enumerate(mat(l))]
 return A,B
def strassen_terms(A,B):
 (a,b),(c,d)=A;(e,f),(g,h)=B
 return [(combine(a,d),combine(e,h),[(0,0),(1,1)]),(combine(c,d),e,[(1,0),(1,1)]),(a,combine(f,h),[(0,1),(1,1)]),(d,combine(g,e),[(0,0),(1,0)]),(combine(a,b),h,[(0,0),(0,1)]),(combine(c,a),combine(e,f),[(1,1)]),(combine(b,d),combine(g,h),[(0,0)])]
@lru_cache(None)
def options(l,r):
 ret=[]
 for side in (0,1):
  A,B=matrices(l,r,side)
  t=[(A[i][k],B[k][j],[(i,j)]) for i,j,k in product(range(2),repeat=3)]
  ret.append((sum(cost(x,y) for x,y,_ in t),'classical',side,t))
  for ps,qs,rs in product(permutations(range(2)),repeat=3):
   a=[[A[i][j] for j in qs] for i in ps];b=[[B[i][j] for j in rs] for i in qs]
   t=[(x,y,[(ps[i],rs[j]) for i,j in outs]) for x,y,outs in strassen_terms(a,b)]
   ret.append((sum(cost(x,y) for x,y,_ in t),'strassen',side,t))
 return ret
@lru_cache(None)
def build(k):
 if k==1:return 0, 'leaf'
 return min((build(l)[0]+build(k-l)[0]+min(x[0] for x in options(l,k-l)),(l,k-l)) for l in range(1,k))
