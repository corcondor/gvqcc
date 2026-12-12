from checkgroup import *
def run():
    s,edits,gains=problem()
    st=sym.State();st.apply(s[:11217])
    quiet=[13,17,28,24,25,29,31]
    D=[0,2,3,4,5,6,8,10,11,12,19,20,22,26,32,33]
    L=[35,16,34,21,18,1,27,9,7,23]
    assert sorted(D+quiet+L)==[j for j,x in enumerate(st.q) if x]
    assert all(row.split()[0] in ['X','CX'] for row in s[11199:11217]) and all(not set(row.split())&{f'q{i}' for i in quiet} for row in s[11199:11217])
    st.q=[st.q[i] for i in D+quiet+L]
    data=pack(st)
    assert len(np.unique(data))==len(data)
    dll=ctypes.CDLL('./coset.so')
    dll.add_coset.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_int,ctypes.c_void_p];dll.add_coset.restype=ctypes.c_uint64
    ds=np.arange(64,dtype='i4');ok=np.zeros((len(ds),65536),'u1')
    count=dll.add_coset(len(data),data.ctypes.data,ds.ctypes.data,len(ds),ok.ctypes.data)
    out=[]
    for d in range(1,64):
        if ok[d,0]:continue
        t=np.concatenate((np.ones(65536,'u1'),ok[0]&ok[d]))
        # Append a dummy kernel coordinate. Group checker removes it again.
        amt=6 if d>=16 else 7
        holes=np.flatnonzero(t==0).astype('i4')
        w=np.zeros(len(t),dtype=np.int64);w[holes]=1
        z=(fwht(fwht(w)**2)//len(w)).astype('i4')
        target=16-2*(amt-1)
        left=glib.poss(len(holes),holes.ctypes.data,z.ctypes.data,17,65536,target)
        out.append(dict(d=d,holes=len(holes),at_least=amt,unresolved=left))
    return dict(pairs=count,quiet=quiet,noncolliding_or_untested=out)
if __name__=='__main__':print(json.dumps(run(),indent=1))
