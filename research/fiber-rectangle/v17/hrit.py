"""Complete finite observation systems over Z/mZ (standard library, Python 3.10+).

B has feature rows and site columns. D has site rows and test columns.
An empty feature matrix is allowed; specify D as one list per site even
if there are no columns. For pedagogy, dense integer operations are used.
"""
from math import gcd,prod
import json
import sys


def eye(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def transpose(A):return [list(c) for c in zip(*A,strict=True)]
def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))
def mm(A,B):return [[dot(row,col) for col in transpose(B)] for row in A]


def smith(A,n):
    """Return diagonal entries, U,V,Vinv with U A V diagonal and positive."""
    M=[row[:] for row in A];m=len(M)
    U=eye(m);V=eye(n);W=eye(n)
    def row(i,j,k):
        for T in (U,M):T[i]=[a+k*b for a,b in zip(T[i],T[j])]
    def col(i,j,k):
        for T in (V,M):
            for r in T:r[i]+=k*r[j]
        W[j]=[a-k*b for a,b in zip(W[j],W[i])]
    diag=[]
    for a in range(min(m,n)):
        while True:
            pivot=min(((abs(M[i][j]),i,j) for i in range(a,m) for j in range(a,n) if M[i][j]),default=None)
            if not pivot:break
            _,i,j=pivot
            for T in (M,U):T[a],T[i]=T[i],T[a]
            for T in (M,V):
                for r in T:r[a],r[j]=r[j],r[a]
            W[a],W[j]=W[j],W[a]
            if M[a][a]<0:row(a,a,-2)
            d=M[a][a]
            for i in range(a+1,m):row(i,a,-(M[i][a]//d))
            for j in range(a+1,n):col(j,a,-(M[a][j]//d))
            if any(M[i][a] for i in range(a+1,m)) or any(M[a][a+1:]):continue
            bad=next((i for i in range(a+1,m) if any(x%d for x in M[i][a+1:])),None)
            if bad is None:
                diag.append(d);break
            row(a,bad,1)
        if not pivot:break
    assert mm(V,W)==eye(n) and mm(W,V)==eye(n)
    assert mm(mm(U,A),V)==M
    assert M==[[diag[i] if i==j and i<len(diag) else 0 for j in range(n)] for i in range(m)]
    assert all(d>0 for d in diag) and all(b%a==0 for a,b in zip(diag,diag[1:]))
    return diag,U,V,W


def analyze(B,D,modulus,reading=None):
    n=len(D);m=modulus
    if type(m) is not int or m<2 or n==0:raise ValueError('Use at least one site and modulus >= 2')
    t=len(D[0]);
    for rows,cols in [(B,n),(D,t)]:
        if any(len(r)!=cols or any(type(x) is not int for x in r) for r in rows):
            raise ValueError('Expected rectangular integer matrices')
    if any(any(row) for row in mm(B,D)):raise ValueError('BD must be zero over the integers')
    db,_,V,Vi=smith(B,n);r=len(db)
    below=mm(Vi,D)[r:]
    dd,U,P,_=smith(below,t);h=n-r-len(dd)
    # Columns of V beyond the rank are the integral kernel basis. On that
    # basis U changes coordinates, so the new basis has columns V_K U^-1.
    # Use column operations on U^t to invert the unimodular matrix U.
    _,left,right,_=smith(transpose(U),len(U))
    invU=transpose(mm(right,left));assert mm(U,invU)==eye(len(U))
    basis=[v[:r]+w for v,w in zip(V,mm([v[r:] for v in V],invU))]
    basis_cols=transpose(basis)
    out={'free_cycle_rank':h,'cycle_torsion':[x for x in dd if x>1],
         'feature_torsion':[x for x in db if x>1],
         'classes_per_feasible_reading':m**h*prod(gcd(m,x) for x in db+dd),
         'extra_balanced':[basis_cols[r+i] for i in range(n-r) if i>=len(dd) or dd[i]>1],
         'residues':[{'column':basis_cols[i],'divisor':x,'read_mod':gcd(x,m)} for i,x in enumerate(db) if x>1]}
    if reading is not None:
        if len(reading)!=t or any(type(x) is not int for x in reading):raise ValueError('Bad reading')
        a=[dot(reading,col)%m for col in transpose(P)]
        if any(a[len(dd):]) or any(b%gcd(x,m) for x,b in zip(dd,a)):
            out['feasible']=False;return out
        f=[0]*n
        for i,(x,b) in enumerate(zip(dd,a)):
            g=gcd(x,m);f[r+i]=(b//g)*pow(x//g,-1,m//g)%(m//g)
        original=f[:r]+[dot(f[r:],v) for v in transpose(U)]
        witness=[dot(original,v)%m for v in transpose(Vi)]
        assert all((dot(witness,col)-b)%m==0 for col,b in zip(transpose(D),reading))
        out.update(feasible=True,one_representative=witness)
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    print(json.dumps(analyze(**json.load(sys.stdin)),indent=2))
