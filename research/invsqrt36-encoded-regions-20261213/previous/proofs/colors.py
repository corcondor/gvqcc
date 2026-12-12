"""Arbitrary encoders on the seven quiet lines with at most 32 codewords.
Original builder Syed Asad Ali. Compile colors.cpp into colors.so before use.
"""
from quiet import *
def analyze():
    st=sym.State();st.apply(rows[:11217])
    v,q,t=enum(st)
    gens=[26,46,78,389,518]
    ds=np.array([functools.reduce(int.__xor__,(g for i,g in enumerate(gens) if j>>i&1),0) for j in range(32)],dtype='i4')
    assert len(set(ds))==32
    lib=ctypes.CDLL('./colors.so');P=ctypes.c_void_p
    lib.color.argtypes=[ctypes.c_int,P,P,P,ctypes.c_int,P,P,P]
    lib.color.restype=None
    R=np.zeros((len(ds),65536),'u1')
    stats=np.zeros((len(ds),2),'i4')
    assert all(a.dtype==np.int32 and a.flags['C_CONTIGUOUS'] for a in [v,q,t,ds,stats])
    lib.color(sym.N,*(a.ctypes.data for a in [v,q,t]),len(ds),ds.ctypes.data,R.ctypes.data,stats.ctypes.data)
    z=np.where(R.ravel())[0]
    left=set(map(int,z))
    assert 0 in left
    assert left=={0,4096,16384,20480}
    max_intersection=max([1]+[sum(v^w in left for w in left) for v in left if v])
    print(json.dumps(dict(sha256=digest,cut=11217,inputs=sym.N,D=D,quiet=quiet,L=L,generators=gens,
        label_deltas=ds.tolist(),dim=21,base_misses=stats[:,0].tolist(),extension_trials=stats[:,1].tolist(),
        residual_per_label=R.sum(1).tolist(),uneliminated=sorted(left),K=len(left),subspace_cap=max_intersection,
        min_AND=(21-(max_intersection.bit_length()-1)+1)//2),indent=2))
if __name__=='__main__':analyze()
