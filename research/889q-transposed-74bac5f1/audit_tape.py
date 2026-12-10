# Audit the exact full KMB after decompressing it.
# Requires numpy; no native simulator required.
import hashlib, struct, sys, numpy as np
p=sys.argv[1]
with open(p,'rb') as f:
    assert hashlib.file_digest(f,'sha256').hexdigest() == '74bac5f1a66e066bc0e2594ac300519010dbc208be30d207683c5280496203e3'
with open(p,'rb') as f:
    assert f.read(16).hex() == 'd750c7d5c329d326e3cc9f6834f2b8bf'
    version,Q,B,R=struct.unpack('<4I',f.read(16))
    counts=struct.unpack('<9Q',f.read(72))
    assert (version,Q,B,R,counts[0]) == (2,889,272556,4165,300561365)
    for _ in range(R):
        t,l=struct.unpack('<QQ',f.read(16)); assert t==0
        f.seek(l,1)
    t,l=struct.unpack('<QQ',f.read(16))
    assert t==1 and l==counts[0]
    off=f.tell()
a=np.memmap(p,dtype='u1',mode='r',offset=off,shape=(l,))
s,n=177915680,122644804
assert a[s-1]==129 and a[s+n]==1
d=a[s:s+n]
paid=(d&48)==48
assert int(paid.sum())==6982539
hm=np.flatnonzero(d==80)
# Coset folds are linear only. The first HMR follows the 11 paid
# compute-root gates. The last HMR precedes only linear unfolding
# and reverse rational_function (plus final clear).
forward=int(paid[:hm[0]].sum())-11
reverse=int(paid[hm[-1]+1:].sum())
assert forward==reverse==3006012
phase=int(paid.sum())-forward-reverse
assert phase==4095*237==970515
print({'forward':forward,'phase':phase,'reverse':reverse,
       'paid':int(paid.sum()),'hmr':int(hm.size),'instructions':n})
