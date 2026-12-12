"""Three reverse degree thresholds for arbitrary replacement helper spaces.
Original InvSqrt builder Syed Asad Ali. Use with core.py, base/witness.json and base/verify.mjs.
"""
from core import *
from functools import lru_cache
I=[1,3,4,6,7,8,9,10]
Y0=[L[i] for i in E]

@lru_cache(maxsize=512)
def mat(S,d):
    """Echelon basis for D_d(S). S contains 1 in position zero."""
    assert S[0]==one
    M={}
    for r in range(1+d):
        for p in combinations(S[1:],r):
            u=reduce(int.__and__,p,one)
            while u and (j:=u.bit_length()) in M:u^=M[j][0]
            if u:M[j]=u,0
            if len(M)==len(data):return M
    return M
@lru_cache(maxsize=32000)
def project(S,d,u):
    return rem(mat(S,d),u)

def screen(helpers,indices=I,detail=None):
    """Returns 2.125, 2.0 or None. None means no conclusion, not feasibility.
    Supply e.g. screen([B[14],B[16],B[18]]). Helpers are truth columns.
    indices=I includes B10. Remove 10 to start immediately after its erasure.
    """
    Z=trim(Y0+[B[i]for i in indices]+list(helpers))[len(Y0):]
    N=len(Z)
    def col(C):return tuple(Y0+[lin(Z,k)for k in C])
    def extend(C,d):
        S=col(C)
        return basis([project(S,d,z) for z in Z])[1]
    def close(C,d):
        while len(C)<N:
            F=extend(C,d)
            if len(F)==len(C):break
            assert len(F)>len(C)
            C=F
        return C
    C2=close([],2)
    C3=close(extend(C2,4),3)
    C4=close(extend(C3,5),4) if len(C3)<N else C3
    if detail is not None:
        detail.update(dims=[len(C)+len(Y0)for C in [C2,C3,C4]]+[len(Y0)+N],
                      basis_masks=[C2,C3,C4],jumps=0,max_free=0)
    if len(C4)==N:return None
    # Jump directly from C2 to outside C4. A subsequent nonquadratic step
    # in reverse remains necessary unless this single jump closes to T.
    J=extend(C2,6)
    M=basis(C2)[0]
    V=trim([rem(M,u)for u in J])
    W=basis(C4)[0]
    for u in span(V)[1:]:
        if solve(W,u)!=None:continue
        D=close(C2+[u],2)
        if detail is not None:
            detail['jumps']+=1
            detail['max_free']=max(detail['max_free'],len(D)+len(Y0))
        if len(D)==N:return 2.0
    return 2.125

if __name__=='__main__':
    for h in [[],[B[14],B[16],B[18]]]:
        for k in [I,I[:-1]]:
            info={}
            print(len(h),k,screen(h,k,info),info)
