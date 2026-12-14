import sys,numpy as np; sys.path.insert(0,'/home/claude/q23'); import av
K=av.parse(open('/home/claude/fa/invsqrt36_1415_5000.kmb','rb').read()); ops=K[-1]; av.K=K
xs=np.arange(1,3133453,dtype=np.uint32); n=len(xs)
st,_,_,_=av.trace(ops,xs,lo=800,hi=8530)
def bits(f):
    if set(f)-{0}: return None
    return np.unpackbits(np.frombuffer(f.get(0,0).to_bytes((n+7)//8,'little'),dtype=np.uint8),bitorder='little')[:n]
for t in (821,2000,4511,6000,7573,7600,8529,8530):
    for wv in (28,30,14):
        b=bits(st[t][wv]) if t in st else None
        if b is None: print(t,wv,'coin/none'); continue
        nz=xs[b==1]
        print(t,wv,'ones',len(nz),'max x',nz.max() if len(nz) else None,'== x<2^k?',[k for k in range(23) if np.array_equal(b,(xs<(1<<k)).astype(np.uint8))])
