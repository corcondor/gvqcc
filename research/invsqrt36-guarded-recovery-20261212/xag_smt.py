"""Data-only restoration on the 191-word projection. Original builder Syed Asad Ali.
Emit SMT-LIB, or test with the system's optional libz3 via ctypes.
Any SAT model still needs width-limited scheduling, phase repair, and KMB verification.
"""
import json,sys
from pathlib import Path
import ctypes as ct,ctypes.util

def encode(k):
    truth=json.loads(Path('loan.json').read_text())['table']
    w=[int(x) for x in truth]
    assert truth['0']==0
    n=len(w)
    def val(f):return '(_ bv%d %s)'%(sum(int(f(x))<<i for i,x in enumerate(w)),n)
    lines=['(set-logic QF_BV)']
    emit=lines.append
    zero=val(lambda x:0)
    bits=['X%d'%i for i in range(8)]
    for i,v in enumerate(bits):
        emit('(define-fun %s () (_ BitVec %d) %s)'%(v,n,val(lambda x:x>>i&1)))
    def select(tag):
        names=[]
        v=zero
        for j,f in enumerate(bits):
            a=tag+'_'+str(j)
            names.append(a)
            emit('(declare-const %s Bool)'%a)
            v=f'(bvxor (ite {a} {f} {zero}) {v})'
        emit(f'(define-fun {tag} () (_ BitVec {n}) {v})')
        return names
    uses=[[]for _ in range(k)]
    for i in range(k):
        a=select(f'A{i}');b=select(f'B{i}')
        # Canonical two-plane. The larger pivot is in A, the smaller
        # pivot in B. Suppress the smaller pivot in A. Any change of
        # basis contributes only an affine term in previous signals.
        emit('(assert (or '+' '.join(b)+'))')
        for j,y in enumerate(b):
            high='(or false '+' '.join(b[j+1:])+')'
            larger='(or false '+' '.join(a[j+1:])+')'
            emit(f'(assert (=> (and {y} (not {high})) (and (not {a[j]}) {larger})))')
        for j in range(i):uses[j].extend((a[8+j],b[8+j]))
        emit(f'(define-fun P{i} () (_ BitVec {n}) (bvand A{i} B{i}))')
        bits.append(f'P{i}')
    z=select('Z')
    for i,u in enumerate(uses):
        emit('(assert (or '+' '.join(u+[z[8+i]])+'))')
    emit('(assert (= Z '+val(lambda x:truth[str(x)])+'))')
    emit('(check-sat)')
    return '\n'.join(lines)+'\n'

def attempt(s,ms):
    P=ct.c_void_p;S=ct.c_char_p
    lib=ct.CDLL(ctypes.util.find_library('z3') or 'libz3.so.4')
    def api(f,ret,*args):
        g=getattr(lib,'Z3_'+f);g.restype=ret;g.argtypes=args;return g
    cfg=api('mk_config',P)()
    ctx=api('mk_context',P,P)(cfg)
    api('del_config',None,P)(cfg)
    run=api('eval_smtlib2_string',S,P,S)
    try:
        result=run(ctx,(f'(set-option :timeout {ms})\n'+s).encode()).decode().strip()
        if result=='sat':result+='\n'+run(ctx,b'(get-model)').decode()
        return result
    finally:api('del_context',None,P)(ctx)
if __name__=='__main__':
    k=int(sys.argv[1])
    if len(sys.argv)<3:print(encode(k),end='')
    else:print(k,attempt(encode(k),int(sys.argv[2])))
