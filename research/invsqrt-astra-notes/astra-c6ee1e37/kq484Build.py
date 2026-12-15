"""2b4ab011: change the L4111 operand representation on R=[4..15], share L7312, clear all sign derivatives."""
from pathlib import Path
import hashlib,sys,tempfile
import kickmix as km
PARENT='2b4ab011e0448e837a2318666c43b5b84e6185224b487d427ef75afdf0a50c26'
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def read(file):
    with tempfile.TemporaryDirectory()as tmp:
        p=Path(tmp)/'local.kmx';km.Circuit.from_file(str(file)).to_file(str(p),format='kmx')
        return p.read_text().splitlines()
guards=[264,265,417,431,439,446,453,459,462,464,6110]
def patch(K,repaired=True):
    assert K[4111]=='CCX q19 q2 q7'
    assert K[7302:7307]==['CX q3 q32','CX q25 q29','CCX q15 q32 q25','CX q25 q29','CX q3 q32']
    assert K[7312]=='CCX q15 q16 q31'and K[7319]=='BIT_INVERT b481 if b291'
    a=['CX q30 q19','CX q30 q2'];b=['CX q31 q25','CX q31 q29']
    fix=[]
    if repaired:
        for j in guards:fix.extend(['Z q15 if b%d'%j,'CZ q15 q3 if b%d'%j,'CZ q15 q31 if b%d'%j])
        for j in [10,25,33]:fix.append('CZ q15 q%d if b1694'%j)
    return K[1:4111]+a+[K[4111]]+a[::-1]+K[4112:7302]+K[7307:7312]+b+[K[7312]]+b[::-1]+K[7313:7319]+fix+K[7319:]
def build(src,dst):
    assert sha(src)==PARENT
    K=['']+read(src);ops=patch(K)
    c=km.Circuit('\n'.join(ops)+'\n');c.to_file(str(dst),format='kmb')
    assert read(dst)==ops
    print('parent',sha(src),'target',sha(dst),'ops',len(c),'maxpaid',c.operation_statistics().num_toffoli_like,'depth',c.reaction_depth(),'Q',c.num_qubits,'bits',c.num_bits)
if __name__=='__main__':build(*sys.argv[1:])
