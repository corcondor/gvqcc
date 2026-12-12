"""All-domain, all-outcome equivalence check of double36 against small.
Use sibling sym.py from the original sign_certificate. Original builder Syed Asad Ali.
"""
from pathlib import Path
import hashlib
import json
import kickmix
import sym

def ops(path):
    return str(kickmix.Circuit.from_file(str(path))).splitlines()

def constants(s):
    q=[x.get(frozenset(),0) for x in s.q]
    assert all(x==sym.scalar(v) for x,v in zip(s.q,q))
    return q

def verify(parent='small.kmb',candidate='double36.kmb'):
    assert hashlib.sha256(Path(parent).read_bytes()).hexdigest()=='117850570fe31942abee7f8f2287952ee188ab1f0b837caae00d2782a9865613'
    a,b=ops(parent),ops(candidate)
    lo,hi=19554+23,19949+23
    end=hi+len(b)-len(a)
    assert a[:lo]==b[:lo] and a[hi:]==b[end:]
    root=sym.State()
    root.apply(a[23:lo])
    assert root.stack==[sym.ONE]
    q=constants(root)
    assert q[8]==q[5]^q[10]^q[11]^q[12]^q[23]^q[33]^(q[5]&q[6])^(q[5]&q[10])^(q[6]&q[10])
    old8,old14=q[8],q[14]
    x,y=root.fork(),root.fork()
    x.apply(a[lo:19692+23],True)
    q=constants(x)
    assert old14==q[9]^q[12]^q[20]^q[24]^q[33]^(q[5]&(q[11]^q[12]^q[20]^q[24]^q[33]))^(q[6]&q[12])^(q[9]&(q[10]^q[12]^q[33]))^(q[10]&(q[11]^q[12]^q[20]^q[24]))
    x.apply(a[19692+23:19753+23],True)
    old9=constants(x)[9]
    x.apply(a[19753+23:hi],True)
    y.apply(b[lo:end],True)
    assert x.q==y.q and x.stack==y.stack==[sym.ONE]
    assert x.sign==y.sign and x.rot==y.rot==[]
    assert len(set(x.hmr))==len(x.hmr) and len(set(y.hmr))==len(y.hmr)
    assert set(x.hmr)-set(y.hmr)=={'b1997','b2007'} and set(y.hmr)<=set(x.hmr)
    assert not any((set(x.hmr)|set(y.hmr))&set(row.split()) for row in a[hi:])
    q=constants(y)
    assert old9==sym.ALL^q[8]^q[10]^q[20]^q[26]^q[31]^q[33]^(q[6]&(q[8]^q[10]^q[20]^q[26]^q[31]))
    return dict(inputs=sym.N,symbolic_HMR=True,parent_window=[lo-23,hi-23],new_window=[lo-23,end-23],
                old_hmr_sites=len(x.hmr),new_hmr_sites=len(y.hmr),
                q8_19554_support=old8.bit_count(),q14_19554_support=old14.bit_count(),q9_19753_support=old9.bit_count(),
                common_sign_terms=len(x.sign),changed_data_wires=0,sign_mismatch=0,
                edited_rotations=0,suffix_reads_of_changed_measurements=0)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable Python assertions')
    print(json.dumps(verify(),indent=2))
