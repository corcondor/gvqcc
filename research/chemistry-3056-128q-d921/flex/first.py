from heavy import *
def setup(k):
 if k in BANKS:
  O=plane_data(k);n=76
 else:
  d,H,P,V,D,O,profile=data(k);n=125 if k else 128
 return O,n
def comb(o,m):return [XX(o[i][j]for i in ids(m))for j in range(len(o[0]))]
def projA(o,m):
 a=comb(o,m);d=bs(a)
 def red0(x):
  for i in sorted(d,reverse=True):
   if x>>i&1:x^=d[i][0]
  return x
 C=null(a)
 O=[[red0(apply(t,j))for j in C]for t in o]
 return O
def trial(k):
 o,n=setup(k)
 for i in (5,13,47):
  m=1<<i
  r=projA(o,m);print(k,i,len(o),rank([sum(x<<(128*j)for j,x in enumerate(row))for row in r]),'empty',sum(not any(v) for v in r),Counter(rank(x) for x in r),flush=True)
  d,st=listall(r);print('got',len(d),st,Counter(x.bit_count()for x in d))
if __name__=='__main__':
 for i in [2,1,11,7]:trial(i)
