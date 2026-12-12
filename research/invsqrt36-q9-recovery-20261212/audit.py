"""Verify the Boolean care set and recover all 17 individual savings from the KMB."""
from build import *
from inv_guard import audit
from native_kmb import NativeKMB
from windows.borrow import patches
from projection.b534 import W,T as MASKS
def costs(kmb):
    k=NativeKMB.read(str(kmb))
    B,guards,_,_,_=audit(k)
    return [B.prob(g) if op.raw&127 in (48,49,50) else 0.0 for op,g in zip(k.ops,guards)]
def check():
    parent=ROOT/'compact36.kmb'
    raw=str(kickmix.Circuit.from_file(str(parent))).splitlines();s=raw[23:]
    p=costs(parent);rows=[]
    h=MASKS[11034][9];values={}
    for j,w in enumerate(W):
        b=w>>7; x=(w&127)^b; f=(h>>j&1)^(b&(x&1))
        assert values.setdefault(x,f)==f
    assert len(W)==191 and len(values)==128
    F=sum(v<<k for k,v in values.items())
    assert F==0x5fa07e85e85e0785e1e1e1871c719ccc
    files=['q9_36.kmb','projection/d5_36.kmb','projection/early36.kmb']
    for name in files:
        fname=ROOT/name
        c=costs(fname);r=str(kickmix.Circuit.from_file(str(fname))).splitlines()[23:]
        start=next(i+1 for i,v in enumerate(r) if v.startswith('HMR q9 b27') and i>8600)
        assert r[start:start+len(borrow(s))]==borrow(s)
        off=start-T0
        temp=[]
        for a,e,seq in patches(s):
            pos=a+off
            assert r[pos:pos+len(seq)]==seq
            old=sum(p[a:e]);new=sum(c[pos:pos+len(seq)])
            temp.append(dict(parent_start=a,parent_end_exclusive=e,old_paid=old,new_paid=new,saved=old-new))
            off+=len(seq)-(e-a)
        if not rows:rows=temp
        assert temp==rows
        assert len(rows)==17 and sum(v['saved'] for v in rows)==11.75
        assert s[8702] not in r and p[8702]==.5
        other=sum(c)-sum(p)+11.75+.5
        assert other==[10.25,10.0,9.5][files.index(name)]
    return dict(status='PASS',words=len(W),projected_words=len(values),F=hex(F),saved_before_restore=11.75,
                b534_saved=0.5,unconditional_products=9,cleanup_paid=[1.25,1.0,0.5],windows=rows)
if __name__=='__main__':print(json.dumps(check(),indent=2))
