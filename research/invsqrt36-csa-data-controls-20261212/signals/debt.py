from full import *
def compute():
 t,I,Q,C=cuts()
 G=[]
 for k,seq,A in words():
  if seq not in ([7,1,5,6,0,8,9],[5,0,3,7,1,9,6]):continue
  X=Q[[15,22][k-4]].copy()
  for a,b,v,w,n in exact(k,seq,A,C,X):
   if (a in w)^(b in w): G.append(xor(C,v)&xor(X,sum(1<<i for i in w)))
 R=[xor(C,v)for v in W]+[sym.ALL]
 L=R+[x for j,x in enumerate(Q[-1])if j not in FQ+[23]]
 M=basis([x&y for i,x in enumerate(L)for y in L[:i+1]])[0]
 V=span(W); B=basis(W)[0]
 S=sorted({rem(B,a&b)for a,b in combinations(V,2)})
 for v in S:
  z=xor(C,v);P=basis([rem(M,z&x)for x in L])[0]
  debt=[rem(P,rem(M,g))for g in G]
  Y=[solve(basis([rem(P,rem(M,h&x))for x in L+[z]])[0],g)!=None for g,h in zip(debt,G[::-1])]
  print(v,[i for i,g in enumerate(span(debt))if g==0],Y)
if __name__=='__main__':compute()
