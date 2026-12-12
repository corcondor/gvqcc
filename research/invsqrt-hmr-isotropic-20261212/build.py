"""Original InvSqrt builder Syed Asad Ali. See NOTICE. Branch-specific recompilation."""
import hashlib, json
from pathlib import Path
import kickmix
from kmb import read,write
from cost import cost

def text(path):
    return str(kickmix.Circuit.from_file(str(path))).splitlines()

def compile_switch():
    # Carry D+r on wire 28. Wire 17 carries r if s=0 and D if s=1.
    pre=['CX q14 q28','CX q17 q28','CX q28 q17 if b519']
    return pre+['CCZ q13 q17 q1 if b522','BIT_INVERT b522','PUSH_CONDITION if b522',
                'CCZ q13 q28 q1 if b519','POP_CONDITION']+pre[::-1]

def build():
    src=Path('small.kmb')
    assert hashlib.sha256(src.read_bytes()).hexdigest()=='117850570fe31942abee7f8f2287952ee188ab1f0b837caae00d2782a9865613'
    hdr=text(src)[:23]
    r=text(src)[23:]
    assert not any('b522' in z.split() for z in r[8239:])
    assert r[16070:16073]==['CZ q11 q9 if b1385','CCX q20 q24 q9','CZ q11 q9 if b1385']
    assert r[15787]=='PUSH_CONDITION if b1385' and r[15794]=='POP_CONDITION'
    assert all(z.split()[0] in ('CZ','Z') for z in r[15788:15794])
    short=[z+' if b1385' for z in r[15788:15794]]
    rr=r[:8225]+compile_switch()+r[8239:15787]+short+r[15795:16070]+r[16071:]
    out='tree36.kmb'
    kickmix.Circuit('\n'.join(hdr+rr)+'\n').to_file(out,format='kmb')
    assert text(out)[23:]==rr
    report={}
    for name in ['compact.kmb','small.kmb',out]:
        buf=Path(name).read_bytes()
        h,g,R=read(buf)
        assert write(h,g,R)==buf
        report[name]=dict(sha256=hashlib.sha256(buf).hexdigest(),instructions=len(R),cost=cost(R))
    print(json.dumps(report,indent=2))

if __name__=='__main__': build()
