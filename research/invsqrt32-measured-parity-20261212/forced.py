from sparse import *
def masks(h,m):
    h=np.asarray(h)
    e=r+B@h.astype('f')
    prior=A[:,27].astype(bool)
    flip=e+h[-1]*(1-2.*prior)
    pos=t-abs(e)<m
    neg=t-abs(flip)<m
    assert not (pos&neg).any()
    return pos,neg
def words32():
    V=np.unpackbits(np.load('11529.npy'),axis=1,bitorder='little')[:,:len(t)]
    words=np.zeros(len(t),dtype=np.uint64)
    for i,row in enumerate(V):
        words|=row.astype(np.uint64)<<i
    assert np.array_equal(words>>31&1,A[:,27])
    return words
if __name__=='__main__':
    words=words32()
    for h,m in [(start,.018)]+[(o['h'],o['m']-.0018) for o in list(map(json.loads,open('runs/sparse.jsonl')))[:9]]:
        p,n=masks(h,m); w=words[p]
        print(m,len(w),int(n.sum()),'rank',end=' ')
        basis={}
        for i in map(int,w^w[0]):
            while i and i.bit_length() in basis:i^=basis[i.bit_length()]
            if i:basis[i.bit_length()]=i
        print(len(basis),np.flatnonzero(p)[:3]+1, 'rare',[(i,int(np.sum(w>>i&1))) for i in range(36) if min(np.sum(w>>i&1),len(w)-np.sum(w>>i&1))<len(w)*.1])
