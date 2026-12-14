"""Joint forward b330/b331 + early exit-sign-pulse reconstruction on certified e23f."""
import hashlib,sys,tempfile
from pathlib import Path
import kickmix as km
PARENT='e23f623183a53697ca6fe960fb0a971b6dedeb3df807885da49ff831bb027712'
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def read(file):
    with tempfile.TemporaryDirectory()as tmp:
        p=Path(tmp)/'local.kmx';km.Circuit.from_file(str(file)).to_file(str(p),format='kmx')
        return p.read_text().splitlines()
def if1(b,ops):return ['PUSH_CONDITION if b%d'%b]+list(ops)+['POP_CONDITION']
def if0(b,ops):return ['BIT_INVERT b%d'%b]+if1(b,ops)+['BIT_INVERT b%d'%b]
def emit(K):
    # g=0. Early measure q23=s before C=K+(x+K)y; F=s+C+x18+Y. b331 is raw and stable.
    p=if1(331,K[12928:12978])
    small=['HMR q23 b1365','CX q9 q21']
    for m in (1365,330):
        small+=['Z q9 if b%d'%m,'CZ q21 q26 if b%d'%m]
    small+=['Z q18 if b1365','Z q15 if b1365','CX q9 q21']
    small+=K[12951:12964]+K[12965:12977]
    p+=if0(331,small)
    p+=K[12978:12983]+K[13394:13401]+['CX q9 q23 if b331']+if0(331,['Z q9 if b1365'])
    p+=K[13403:13417]+['HMR q23 b1365 if b331']+K[13418:13476]
    # v R cleared with old Y alive. q7=J+q20.
    p+=K[13082:13086]+['SWAP q7 q14','CX q20 q14']
    # Recreate h only on the branch that actually reads it.
    pulse=['CX q16 q26','CX q20 q16','CX q14 q16','CCX q26 q16 q23','CX q14 q16','CX q20 q16','CX q16 q26',
           'X q23','CX q34 q23','CX q35 q23','CX q16 q23']
    p+=if1(1354,pulse+K[13092:13292]+K[13293:13296])
    p+=K[13296:13300]+if1(1354,K[13300:13306])+K[13306:13312]
    return p
def build(src,dst):
    assert sha(src)==PARENT
    K=['']+read(src)
    assert K[12928]=='CX q9 q21' and K[13567]=='POP_CONDITION'
    p=K[12983:12991]+if1(6102,K[12928:12983]+K[12992:13312])+if1(6101,emit(K))
    ops=K[1:12928]+p+K[13568:]
    c=km.Circuit('\n'.join(ops)+'\n');c.to_file(str(dst),format='kmb')
    assert read(dst)==ops
    print('parent',sha(src),'target',sha(dst),'ops',len(c),'maxpaid',c.operation_statistics().num_toffoli_like,'depth',c.reaction_depth(),'Q',c.num_qubits,'bits',c.num_bits,'window',len(p))
if __name__=='__main__':build(*sys.argv[1:])
