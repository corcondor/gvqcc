"""Architecture-independent spectral obstruction for InvSqrt.
Requires numpy. Run: python phase_spectrum_bound.py
The arithmetic is integer-exact modulo 2^61, using the verifier's target
rounding and tolerance. No circuit synthesis or official score is claimed.
"""
import math
import numpy as np
import json

def fwht(a):
    n = len(a)
    for i in range(n.bit_length()-1):
        h = 1 << i
        t = a.reshape(-1, 2*h)
        l, r = t[:, :h].copy(), t[:, h:].copy()
        t[:, :h], t[:, h:] = l+r, l-r
    return a

def targets(xs):
    rs = [math.isqrt((1 << 130)//x) for x in xs]
    # One extra tick per input safely covers phase-rounding uncertainty.
    tol = sum(r >> 25 for r in rs)
    a = np.fromiter((((r+1)>>1)&((1<<64)-1) for r in rs),
                    dtype=np.uint64, count=len(rs))
    return a, tol + len(rs)

def main():
    n = 1 << 21
    a, E = targets(range(1,n))
    a = np.concatenate([np.zeros(1,dtype=np.uint64),a])
    E += 1
    M = 1 << 61
    z = np.sort(fwht(a)[1:] & np.uint64(M-1))
    ext = np.concatenate([z,z+np.uint64(M)])
    r = np.searchsorted(ext,z+np.uint64(2*E),side='right')
    K = int((r-np.arange(n-1)).max())
    S = n-1-K
    assert (E,K,S)==(3182919780924121,69331,2027820)
    # Full odd affine cube, no unknown x=0 phase.
    n2 = 1 << 20
    a2,E2 = targets(range(1,2*n2,2))
    z2 = fwht(a2)[1:] & np.uint64(M-1)
    d2 = np.minimum(z2,np.uint64(M)-z2)
    S2 = int(np.count_nonzero(d2>E2))
    assert S2==1048319
    report=dict(scope="exact integer phase target only; no KMB synthesis",
        partial_cube_dimension=21, E_ticks=E, max_circular_arc_count=K,
        certified_spectral_support_lower_bound=S,
        full_odd_cube_dimension=20, full_odd_cube_certified=S2,
        R_min_by_paid=[(p,(S+(1<<(2*p))-1)//(1<<(2*p))) for p in range(10)],
        R33_paid_lower_bound=math.ceil(math.log2(S/33)/2))
    print(json.dumps(report,indent=2))
if __name__ == "__main__":
    main()
