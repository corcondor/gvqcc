"""Exact full-domain check of the cubic carry debt on the attached parent.
Research only. Original circuit builder: Syed Asad Ali (Apache-2.0).
"""
from repro import *
from pathlib import Path

def audit(chunk=262144):
    counts=[0]*4; checked=0
    for lo in range(1,N+1,chunk):
        xs=np.arange(lo,min(lo+chunk,N+1),dtype=np.uint32)
        st,*_=trace(K[-1],xs,9071,9101)
        A=(1<<len(xs))-1
        def v(t,j):
            f=st[t][j];assert set(f)<={0},(t,j)
            return f.get(0,0)
        P=v(9071,0)&v(9071,34)
        u,w,z=(v(9085,j) for j in (21,24,34))
        k=v(9085,15)
        k0=u^(u&w)^z^(u&z)^(w&z)
        debt=P&(A^u^w)
        assert k==k0^debt,(lo,'carry identity')
        for a,t,j,l in [(0,9087,18,29),(1,9093,1,25),(2,9100,27,31)]:
            counts[a]+=debt.bit_count();debt&=v(t,j)^v(t,l)
        counts[3]+=debt.bit_count();checked+=len(xs)
    out={'parent_sha256':hashlib.sha256(raw).hexdigest(),'inputs':checked,'identity':'k = u ^ (u&w) ^ z ^ (u&z) ^ (w&z) ^ P&(1^u^w)','positions':{'P':9071,'u,w,z,k':9085,'propagations':[9087,9093,9100]},'debt_counts':counts}
    print(json.dumps(out,indent=2));(D/'gauge_identity.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':audit()
