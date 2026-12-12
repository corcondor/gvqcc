from fullrank import *
import kickmix
s=str(kickmix.Circuit.from_file('flex36.kmb')).splitlines()[23:]
C=[i for i,r in enumerate(s) if r.startswith('CSWAP') and i>=19400]
P=dict(trace(8192,[19386,19402,19432]+C+[19702,19884]))
S=P[19386];E=P[19402];F=P[19432]
flags=[P[i][23]for i in C]
if __name__=='__main__':
 for c in [S,S+[E[23]],S+[E[23]]+flags]:
  print(len(trim(c)),len(trim(c+flags)))
 print('controls quotient')
 for i,f in zip(C,flags):
  z=solve(basis(S+[E[23]]+[F[j]for j in [8,25,31,30,9,24]])[0],f)
  print(i,inds(z))
 print('earliest flag')
 for k in (24,9,30,31,25,29,8,28,17):
  V=P[19884]
  A=[i for i in C if solve(basis(P[i])[0],V[k])==None]
  print(k,A[0]if A else 'all', 'earliest omit')
