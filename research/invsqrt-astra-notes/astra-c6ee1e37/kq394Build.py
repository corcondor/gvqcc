"""Replace the b2147-only two-carry segment by one decomposed cubic on live entry variables."""
from pathlib import Path
import hashlib,sys,tempfile
import kickmix as km
PARENT='5be290d077eb392bfcf62ca71ab6c84dc1344429f3669da166a0a31ac8904248'
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def read(file):
    with tempfile.TemporaryDirectory()as tmp:
        p=Path(tmp)/'local.kmx';km.Circuit.from_file(str(file)).to_file(str(p),format='kmx')
        return p.read_text().splitlines()
def if1(b,ops):return ['PUSH_CONDITION if b%d'%b]+list(ops)+['POP_CONDITION']
def if0(b,ops):return ['BIT_INVERT b%d'%b]+if1(b,ops)+['BIT_INVERT b%d'%b]
forms=[[18,21,23,33,35],[15,16,21],[9,21,26]]
support=[(-1,-1),(15,-1),(15,1),(15,9),(16,-1),(16,9),(21,9),(21,16),(23,-1),(23,18),(26,15),(26,16),(26,21),(27,-1),(33,15),(33,18),(33,23),(35,15),(35,18),(35,23)]
def pre():
    A=['CX q%d q%d'%(q,row[0]) for row in forms for q in row[1:]]
    p=A+['CCZ q18 q15 q9']+A[::-1]
    p+=['NEG'if i<0 else 'Z q%d'%i if j<0 else 'CZ q%d q%d'%(i,j)for i,j in support]
    p+=['Z q15','Z q1']
    return [s for s in p if s!='Z q15']
def build(src,dst):
    assert sha(src)==PARENT
    K=['']+read(src)
    assert K[12941]=='BIT_INVERT b6102 if b6103' and K[13538]=='CX q18 q9' and K[13545]=='CX q9 q23 if b331'
    assert all('b6104'not in s.split()for s in K)
    guard=if0(325,if0(331,['BIT_INVERT b6104 if b2147']))
    change=if1(6104,['BIT_INVERT b6101','BIT_INVERT b6102']+pre())
    mid=if1(6104,['CZ q9 q21','CZ q9 q34'])
    ops=K[1:12941]+guard+change+K[12941:13538]+mid+K[13538:13545]+['Z q9 if b6104']+K[13545:]
    c=km.Circuit('\n'.join(ops)+'\n');c.to_file(str(dst),format='kmb')
    assert read(dst)==ops
    print('parent',sha(src),'target',sha(dst),'ops',len(c),'maxpaid',c.operation_statistics().num_toffoli_like,'depth',c.reaction_depth(),'Q',c.num_qubits,'bits',c.num_bits,'lines',len(guard),len(change),len(mid))
if __name__=='__main__':build(*sys.argv[1:])
