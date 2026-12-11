#!/usr/bin/env python3
"""Factor the exact common parity constraint of four disjoint-phase clauses."""
import json,sys,hashlib
from pathlib import Path
from decimal import Decimal as D
from fractions import Fraction as F
import kickmix as km
from triples import ThreeWorkspace
from upstream.emit import cc,conj,parent_lines

eqmask=(1<<25)|(1<<31)
def quot(block):
    rows=[(v|((1^e)<<36)) for v,e in block]
    spans={0}
    for row in rows:spans|={x^row for x in spans}
    assert eqmask in spans
    # Restrict to q25=q31: kernel is exactly the shared form.
    ab=[]
    for v,e in block:
        if v>>25&1:v^=eqmask
        if v==0:assert e==1;continue
        z=v|((1^e)<<36)
        have={0}
        for a,b in ab:have|={x^a^((1^b)<<36) for x in have}
        if z not in have:ab.append((v,e))
    assert len(ab)==len(block)-1
    return ab

def prepare_keep(forms):
    block=[list(x) for x in forms]
    pre=[];ctrl=[]
    for j,(v,inv) in enumerate(block):
        k=next(i for i in range(36) if v>>i&1 and i not in ctrl and i not in (25,31))
        for z in range(j+1,len(block)):
            if block[z][0]>>k&1:
                block[z][0]^=v^(1<<k)
                block[z][1]^=inv
        pre.extend(f'CX q{i} q{k}' for i in range(36) if i!=k and v>>i&1)
        if inv:pre.append(f'X q{k}')
        ctrl.append(k)
    return pre,ctrl

class EqualityWorkspace(ThreeWorkspace):
    def add(self,block,last=False):
        pre,ctrl=prepare_keep(block)
        a,b,c,d,e=ctrl[:5]
        h=[f'X q{a}',f'X q{d}',f'X q{e}']+conj(ctrl[5:],d,e)+[cc(20,d,a)]
        self.ops+=pre+self.triple(a,b,c,20,19)+[cc(d,e,20)]+h+[cc(19,a,18)]
        if last:
            self.m=self.fresh()
            # q18=q31 XOR C. On q25 != q31, temporarily expose just q31.
            # q25 and q31 are still their original values, not parity pivots.
            self.ops+=['CX q31 q25','CSWAP q25 q18 q31','PHASE','CSWAP q25 q18 q31','CX q31 q25',
                       f'HMR q18 b{self.m}',f'CZ q19 q{a} if b{self.m}']
        self.ops+=h[::-1]+self.erase(20,d,e)+self.erase_triple(19,a,b,c)+pre[::-1]
    def sign(self,block):
        pre,ctrl=prepare_keep(block)
        a,b,c,d,e,f,g,h=ctrl[:8]
        tmp=[f'X q{d}',f'X q{g}',f'X q{h}']+conj(ctrl[8:],g,h)+[cc(20,g,d)]
        self.ops+=pre+self.triple(a,b,c,20,18)+self.triple(d,e,f,20,19)+[cc(g,h,20)]
        self.ops+=tmp+[f'CCZ q18 q19 q{d}']+tmp[::-1]
        self.ops+=self.erase(20,g,h)+self.erase_triple(19,d,e,f)+self.erase_triple(18,a,b,c)+pre[::-1]

def emit(parent,plan,dest):
    orig=parent_lines(parent)
    assert orig[11529]=='X q31' and orig[11664]=='X q33' and orig[11710]=='HMR q20 b529'
    assert all('q20' not in line.split() for line in orig[11664:11710])
    blocks=sorted(map(quot,plan['blocks']),key=len)
    ops,counts=EqualityWorkspace().generate(blocks)
    w=plan['weights'][:]
    theta=D(str(w.pop()))/D(10**12)
    rows=[]
    for n,line in enumerate(orig):
        if n in (10983,11710):continue
        if line.startswith('Z_POW') and ' if ' not in line and F(line.split()[-1]).denominator>4:
            angle=theta if n==11528 else D(line.split()[2])/2+D(str(w.pop(0)))/D(10**12)
            line=f'Z_POW {"q18" if n==11528 else line.split()[1]} {D(round(angle*(1<<75)))/D(1<<74):f}'
        if n==11528:
            phase=line;continue
        if n==11664:
            rows.extend([orig[11710],'X q31'])
            rows.extend(phase if op=='PHASE' else op for op in ops)
            rows.append('X q31')
        rows.append(line)
    assert not w
    c=km.Circuit('\n'.join(rows)+'\n')
    c.to_file(str(dest),format='kmb')
    return dict(sha256=hashlib.sha256(Path(dest).read_bytes()).hexdigest(),ops=len(c),width=c.num_qubits,
                block_sizes=list(map(len,blocks)),counts=counts,
                expected_extra_paid=counts[0]+counts[1]/2-len(blocks)+.5)
if __name__=='__main__':
    print(json.dumps(emit(sys.argv[1],json.loads(Path(sys.argv[2]).read_text()),sys.argv[3]),indent=2))
