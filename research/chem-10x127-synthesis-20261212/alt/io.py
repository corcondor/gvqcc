from sym import *
def calc(k):
 lines,c,i,s=inspect(k)
 cs,m,hs,hmr=sym(lines)
 outs=[j for j,x in enumerate(c) if x[3]<46]
 ns=[(a>>47)for j in outs for a in cs[j]]
 def tr(rows):
  return [sum(((r>>i)&1)<<j for j,r in enumerate(rows))for i in range(82)]
 z=tr(ns)
 print(k,len(basis(ns)),len(basis(z+m[:82])),min(t.bit_count()for t in z),len(basis([a for a in m if a])), flush=True)
if __name__=='__main__':
 for k in range(15):calc(k)
