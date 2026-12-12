"""Retain the first prefix product across multiple InvSqrt arithmetic blocks.
Original builder Syed Asad Ali. See NOTICE. Wider negative control, no adoption.
"""
import hashlib
from pathlib import Path
import json
import kickmix
from kmb import read
from cost import cost

def build():
    original=Path('small.kmb')
    assert hashlib.sha256(original.read_bytes()).hexdigest()=='117850570fe31942abee7f8f2287952ee188ab1f0b837caae00d2782a9865613'
    raw=str(kickmix.Circuit.from_file(str(original))).splitlines()
    h,r=raw[:23],raw[23:]
    assert r[15620:15622]==['CCX q6 q5 q7','CCX q7 q10 q9']
    assert r[15629:15631]==['HMR q7 b1771','CZ q6 q5 if b1771']
    assert [i for i,z in enumerate(r) if 'b1771' in z.split()]==[15629,15630]
    assert [i for i,z in enumerate(r) if 'b1406' in z.split()]==[15995,15996]
    assert not any(set(z.split())&{'q6','q5'} for z in r[15635:15985])
    middle=[z.replace('q7','q36') for z in r[15620:15629]]
    repair=['PUSH_CONDITION if b1403','X q10','X q24',
            'CCX q36 q10 q7','CCZ q7 q26 q24','HMR q7 b1405','CZ q36 q10 if b1405',
            'X q24','X q10','POP_CONDITION','HMR q36 b1771','X q6','X q5',
            'CZ q6 q5 if b1771','X q5','X q6']
    result=h+r[:15620]+middle+r[15631:15985]+repair+r[16002:]
    f=Path('wide37_rejected.kmb')
    kickmix.Circuit('\n'.join(result)+'\n').to_file(str(f),format='kmb')
    data=f.read_bytes()
    head,_,rows=read(data)
    assert head[2]==37
    before=cost(read(original.read_bytes())[2])
    after=cost(rows)
    assert before['paid']=='1431' and after['paid']=='2861/2'
    return dict(parent=before,child=after,sha256=hashlib.sha256(data).hexdigest())

if __name__=='__main__':
    print(json.dumps(build(),indent=2))
