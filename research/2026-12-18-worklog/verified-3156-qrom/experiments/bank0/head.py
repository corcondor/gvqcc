from real import *
def col(v,x):return sum(((v>>(x*16+t*128))&65535)<<(16*t)for t in range(10))
def sep(v):
 c=col(v,0)
 return [(col(v,x)^c)&((1<<144)-1) for x in range(1,8)]
def desc(v):return tuple(min(t.bit_count(),144-t.bit_count()) for t in sep(v))
def info(k):
 q,tr,ph,hist,events=simulate(k,save=True)
 init=getwords(k-1)
 orig=[F]+addr+[init[i*7+5]^init[i*7+6]for i in range(5)] if k else [F]+addr
 print('tags',list(map(desc,orig[12:])))
 for i,(pc,w,x,y,z)in enumerate(tr):
  if i<10 or 79<=i<91 or 108<=i<116 or i>223:
   print(k,i,w[2],desc(x),desc(y),'rk',rank(sep(x)+sep(y)))
if __name__=='__main__':
 for k in [1,0]:info(k)
