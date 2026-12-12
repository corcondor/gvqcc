from identify import *
V=P[19884];fq=[24,9,30,31,25,29,8,28,17,13]; f=[V[i]for i in fq]
G=[S[i] for i in [36,13,17,28,29]]
Required=trim(G+flags+[E[23]])
print(len(Required))
def lift(A,Z):
 W=basis(Z)[0];M=basis(A)[0]
 # shortest linear controls
 masks=sorted(range(2,1<<len(A),2),key=lambda x:(x.bit_count(),x))
 for a in masks:
  for b in masks:
   D=lin(A,a)&lin(A,b)
   if rem(M,D) and not rem(W,D):
    print('add',inds(a),inds(b),inds(solve(basis(f+[S[36]])[0],D)))
    return D
while len(G)<10:
 D=lift(G,Required)
 if not D:break
 G.append(D)
print('final',len(G))
for i in (0,1,2,3,4,5):
 h=[j for j in [0,3,5,8]if j>=i]
 U=[S[36]]+[f[j]for j in range(i,10)if j not in h]+[f[j]^f[h[-1]] for j in h[:-1]]
 print(i,h,len(trim(U)),[inds(x)for x in basis(U)[1]])
 lift(U,U+[f[h[0]]])
