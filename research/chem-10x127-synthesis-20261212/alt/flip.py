from sym import *
def investigate(k):
 lines,c,ii,subs=inspect(k);cs,m,hs,hmr=sym(lines)
 out=[j for j,x in enumerate(c) if x[3]<46]
 if k in [5,7,11]:out=[j for j in out if not any(((a|b)>>(47+j))&1 for a,b in cs)]
 start=[ALL]+init(k)[:46]+[x[2] for j,x in enumerate(c)if j not in out]
 B=basis(start+[c[j][2] for j in out])
 # Test whether changing one control to any linear form produces another vector in the product space.
 keys=[]
 for z,j in enumerate(out):
  for side,a in enumerate(c[j][:2]):
   C=B.copy();hs=[]
   for i,b in enumerate(start):
    x,t=reduce(C,a&b)
    if x:C[x.bit_length()]=(x,t)
    elif t>>len(start):hs.append(t>>len(start))
   L=basis(hs)
   if len(L)>1:
    other=list(set(t[0] for t in L.values())-{1<<z})
    keys.append([j,side,[(a.bit_count(),[out[j]for j in range(len(out))if a>>j&1][:7])for a in other[:4]]])
 print(k,len(c),len(out),len(keys),keys[:4],flush=True)
if __name__=='__main__':
 for k in [2,3,9,10,13,14,4,6,8,12,0,1,5,7,11]:investigate(k)
