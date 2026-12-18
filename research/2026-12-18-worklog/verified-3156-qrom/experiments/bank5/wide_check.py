"""Diagnostic only. This XOR-AND network does not satisfy the ANGLE width bound."""
from pathlib import Path
import hashlib,json,numpy as np
def main():
    cert=json.loads(Path('bank5_wide.json').read_text())
    data=Path('dfthcsos/submission.npz').read_bytes()
    assert hashlib.sha256(data).hexdigest()==cert['npz_sha256']
    words=np.load('dfthcsos/submission.npz')['angle_words']
    n=1219
    def mask(v):
        return int.from_bytes(np.packbits(np.asarray(v,dtype=np.uint8),bitorder='little'),'little')
    def word(k):
        return [mask((words[:,5*k+i//7]>>(i%7))&1) for i in range(35)]
    def bits(z):
        while z:
            e=z&-z
            yield e.bit_length()-1
            z^=e
    addr=[mask((np.arange(n)>>i)&1)for i in range(11)]
    for k in (4,5):
        d=word(k)
        trg=word(9-k)
        w=[(1<<n)-1,*addr,*[d[5+7*i]^d[6+7*i]for i in range(5)]]
        def get(z):
            t=0
            for j in bits(z):t^=w[j]
            return t
        def put(i,z):
            j=i+i//6
            d[j]^=z
            if j%7==5:d[j+1]^=z
        for a,b in cert['head']:
            w.append(get(a)&get(b))
        for i,u in enumerate(cert['affine']):put(i,get(u))
        for a,b,t in cert['tail']:
            v=get(a)&get(b)
            for i in bits(t):put(i,v)
        assert d==trg
        for a,b in reversed(cert['head']):
            measured=w.pop()
            assert (measured^(get(a)&get(b)))==0
        assert len(w)==17
    print(json.dumps(dict(bank=5,head=len(cert['head']),tail=len(cert['tail']),paid=len(cert['head'])+len(cert['tail']),all_held_width=46+len(cert['head']),transitions=2*n,classification='DIAGNOSTIC_ONLY_WIDTH_EXCEEDED')))
if __name__=='__main__':main()
