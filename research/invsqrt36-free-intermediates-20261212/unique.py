from pivot import *
from screen import screen
S=trim(Y+X)
def trace(eqs):
 U=B[:11]
 for a,b,c in eqs:U.append((combine(U,a)&combine(U,b))^combine(U,c))
 return U
def canon(U):
 m=basis(U)[0]
 return tuple(rem({j:k for j,k in m.items() if j<p},v) for p,(v,r) in sorted(m.items()))
