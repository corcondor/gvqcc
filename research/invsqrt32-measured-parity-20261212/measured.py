"""Syed Asad Ali parent circuit. Substitute a measured XOR of parity conjunctions.
Adapted from the 36Q selector in corcondor/gvqcc #685. See NOTICE."""
import sys, json, hashlib
from pathlib import Path
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
import kickmix as km
from upstream.emit import cc, conj, parent_lines
getcontext().prec=150

def prepare(forms):
    block=[r[:] for r in forms]
    pre,ctrl=[],[]
    for j,(v,inv) in enumerate(block):
        k=next(i for i in range(36) if v>>i&1 and i not in ctrl)
        for z in range(j+1,len(block)):
            if block[z][0]>>k&1:
                block[z][0]^=v^(1<<k)
                block[z][1]^=inv
        pre.extend(f'CX q{i} q{k}' for i in range(36) if i!=k and v>>i&1)
        if inv: pre.append(f'X q{k}')
        ctrl.append(k)
    return pre,ctrl

class Network:
    def __init__(self):
        self.coin=2146
        self.ops=[]
    def fresh(self):
        i=self.coin
        self.coin+=1
        return i
    def erase(self,t,a,b):
        i=self.fresh()
        return [f'HMR q{t} b{i}',f'CZ q{a} q{b} if b{i}']
    def add(self,block,last=False):
        pre,ctrl=prepare(block)
        a,b=ctrl[:2]
        # q19 = a*b. Conditional on this flag, complemented a,b are clean.
        h=[f'X q{a}', f'X q{b}']+conj(ctrl[2:],a,b)
        self.ops+=pre+[cc(a,b,19)]+h+[cc(19,a,18)]
        if last:
            self.m=self.fresh()
            self.ops+=['PHASE',f'HMR q18 b{self.m}',f'CZ q19 q{a} if b{self.m}']
        self.ops+=h[::-1]+self.erase(19,a,b)+pre[::-1]
    def sign(self,block):
        pre,ctrl=prepare(block)
        a,b,c,d=ctrl[:4]
        h=[f'X q{c}',f'X q{d}']+conj(ctrl[4:],c,d)
        self.ops+=pre+[cc(a,b,18),cc(c,d,19)]+h+[f'CCZ q18 q19 q{c}']+h[::-1]
        self.ops+=self.erase(19,c,d)+self.erase(18,a,b)+pre[::-1]
    def generate(self,blocks):
        self.ops+=['CX q31 q18']
        for j,b in enumerate(blocks): self.add(b,j==len(blocks)-1)
        split=len(self.ops)
        self.ops+=[f'PUSH_CONDITION if b{self.m}','Z q31']
        for b in blocks[:-1]:self.sign(b)
        self.ops+=['POP_CONDITION']
        paid=lambda seq:sum(line.split()[0] in ('CCX','CCZ','CSWAP') for line in seq)
        return self.ops,[paid(self.ops[:split]),paid(self.ops[split:])]

def emit(parent,plan,dest):
    blocks=plan['blocks']
    for b in blocks:
        assert all(not (v&sum(1<<i for i in (18,19,20,31))) for v,_ in b)
    P,counts=Network().generate(blocks)
    weights=plan['weights'][:]
    theta=D(str(weights.pop()))/D(10**12)
    lines=[]
    for n,line in enumerate(parent_lines(parent),1):
        if n==10984: continue
        if line.startswith('Z_POW') and ' if ' not in line and F(line.split()[-1]).denominator>4:
            angle=theta if n==11529 else D(line.split()[2])/2+D(str(weights.pop(0)))/D(10**12)
            wire='q18' if n==11529 else line.split()[1]
            line=f'Z_POW {wire} {D(round(angle*(1<<75)))/D(1<<74):f}'
        if n==11529:lines.extend([line if op=='PHASE' else op for op in P])
        else:lines.append(line)
    assert not weights
    c=km.Circuit('\n'.join(lines)+'\n')
    c.to_file(str(dest),format='kmb')
    return dict(sha256=hashlib.sha256(Path(dest).read_bytes()).hexdigest(),ops=len(c),width=c.num_qubits,counts=counts,expected_extra_paid=counts[0]+counts[1]/2)
if __name__=='__main__':
    print(json.dumps(emit(sys.argv[1],json.loads(Path(sys.argv[2]).read_text()),sys.argv[3]),indent=2))
