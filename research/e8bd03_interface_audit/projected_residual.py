"""Independent quotient-tensor reconstruction from the peer's 616-paid design.

Changed stochastic predicate: four independent nonzero scales, 63 quotient
coordinates and systematic [I57|Toeplitz57x6]. Not a full-decoder splice.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'fused_residual'))
from compile_fused import FusedCircuit,LinearForms,route
from donor_mixed import rank99,m24,DEL
from primitives import TERMS,mul,bits,D

KERNELS=((6926691,7110293),(6926691,7110293),(1447,2420),(1447,2420,3794))


class Quotient:
    def __init__(self,width,kernel):
        self.width=width;self.basis={}
        for x in kernel:
            v=x
            while v:
                p=v.bit_length()-1
                if p in self.basis:v^=self.basis[p]
                else:self.basis[p]=v;break
            assert v
        self.keep=[i for i in range(width) if i not in self.basis]
        assert all(self(x)==0 for x in kernel)
        assert all(self(1<<p)==1<<i for i,p in enumerate(self.keep))
    def __call__(self,x):
        for p in sorted(self.basis,reverse=True):
            if x>>p&1:x^=self.basis[p]
        return sum((x>>p&1)<<i for i,p in enumerate(self.keep))


@lru_cache(None)
def profile():
    result=[];offset=0
    for i,kernel in enumerate(KERNELS):
        width=24 if i<2 else 12;Q=Quotient(width,kernel)
        full=rank99 if width==24 else TERMS
        terms=[(l,Q(z)) for l,z in full if Q(z)]
        assert len(terms)==(96,96,39,36)[i]
        f=m24 if width==24 else mul
        for a in range(width):
            for b in range(width):
                got=0
                for l,z in terms:
                    if l>>a&1 and l>>b&1:got^=z
                assert got==Q(f(1<<a,1<<b))
        result.append((width,Q,route(terms),offset));offset+=len(Q.keep)
    assert offset==63
    return result


def probability_bound():
    q=4096;f=q*q
    # The fixed-depth nonzero sampler draws twice, then replaces a second zero
    # by one. Its maximum mass is (F+2)/F^2, not exactly uniform on F\{0}.
    de=3*Fraction(f+2,f*f);d2=3*Fraction(q+2,q*q);d3=7*Fraction(q+2,q*q)
    rows=[]
    for x in range(0,33,2):
        for l in range(33-x):
            pe=Fraction(x*(q+2),q**3);pb=Fraction(l,q)
            value=(pe+(1-pe)*de)**2*(pb+(1-pb)*d2)*(pb+(1-pb)*d3)
            rows.append((value,x,l))
    v,x,l=max(rows);bound=v+Fraction(1,2**57)
    return dict(numerator=bound.numerator,denominator=bound.denominator,upper=float(bound),
                maximizing_nonbase_roots=x,maximizing_base_roots=l,hash_bits=57,
                assumptions=['fixed degree<=32 nonzero residual before all fresh randomness',
                             'independent sampler bits','four independent nonzero scales'])


@lru_cache(None)
def coefficient_forms(width,mask):
    f=m24 if width==24 else mul
    return tuple(sum(1<<j for j in range(width) if (f(1<<j,1<<k)&mask).bit_count()&1) for k in range(12))


def make(diag=False):
    c=FusedCircuit();T=c.random(62);debt,phase,zero=c.alloc(3);shown=dict(T=T,evaluations=[],scales=[],root_coins=[])
    rout=list(range(816,873));tempA,tempB,prod=873,874,875
    rowmap=LinearForms(c,T,7);complement={}
    def row(z,offset):
        v=z<<offset;out=[]
        for k in range(57):
            mask=sum(1<<(k+5-j) for j in range(6) if v>>(57+j)&1)
            constant=v>>k&1
            if not mask:
                if constant:out.append((rout[k],None))
            else:
                b=rowmap.get(mask)
                if constant:
                    if mask not in complement:
                        t=c.alloc(1)[0];c.one(t);c.cx(b,t);complement[mask]=t
                    b=complement[mask]
                out.append((rout[k],b))
        return out
    def nonzero(width):
        a=c.random(width);b=c.random(width);c.one(zero)
        for x in a:c.clearif(x,zero)
        c.push(zero);c.copy(b,a);c.pop();c.one(zero)
        for x in a:c.clearif(x,zero)
        c.setif(zero,a[0]);return a
    def const(v):a=c.alloc(12);c.const(a,v);return a
    def add(a,b):
        t=c.alloc(12);c.copy(a,t)
        for x,y in zip(b,t):c.cx(x,y)
        return t
    def cmul24(a,b):
        p,q,t=[c.alloc(12) for _ in range(3)]
        c.clmul(a[:12],b[:12],p);c.clmul(a[12:],b[12:],q)
        c.clmul(add(a[:12],a[12:]),add(b[:12],b[12:]),t)
        lo,hi=c.alloc(12),c.alloc(12);c.copy(p,lo);c.lin(q,lo,DEL,reset=False);c.copy(t,hi)
        for x,y in zip(p,hi):c.cx(x,y)
        return lo+hi
    def powers_ext(h,l):
        sa,sb,ab,q=[c.alloc(12) for _ in range(4)]
        for t in sa+sb:c.zero(t)
        for i in range(12):
            for j in bits(mul(DEL,mul(1<<i,1<<i))):c.cx(h[i],sa[j])
            for j in bits(mul(1<<i,1<<i)):c.cx(l[i],sb[j])
        c.clmul(h,l,ab);c.copy(sa,q)
        for a,b,t in zip(sb,ab,q):c.cx(a,t);c.cx(b,t)
        ps=[(const(1),const(0)),(const(0),const(1)),(q,h)]
        for j in range(3,D):
            u,v=ps[-1];a,b=c.alloc(12),c.alloc(12);c.clmul(q,v,a);c.clmul(h,v,b)
            for x,y in zip(u,b):c.cx(x,y)
            ps.append((a,b))
        return ps
    matrices={}
    def columns(src):
        key=tuple(src)
        if key not in matrices:
            lm=LinearForms(c,src,2)
            matrices[key]=[[lm.get(sum(1<<i for i in range(12) if mul(1<<i,1<<k)>>j&1))
                            for j in range(12)] for k in range(12)]
        return matrices[key]
    def shear(first,mats):
        for bank in range(4):
            start=bank*D*12
            for j,mat in enumerate(mats,first):
                for i,col in enumerate(mat):
                    for k,b in enumerate(col):c.qc(start+12*j+i,start+k,b)
    def coeff(lm,mask,width):return [lm.get(v) for v in coefficient_forms(width,mask)]
    evals=[]
    for width,Q,terms,offset in profile():
        if width==24:
            h=nonzero(12);l=c.random(12);ps=powers_ext(h,l);alpha=l+h;first=2
            shown['evaluations'].append([h,l])
        else:
            a=c.random(12);ps=[(const(1),),(a,)];alpha=None;first=1
            for j in range(2,D):v=c.alloc(12);c.clmul(ps[-1][0],a,v);ps.append((v,))
            shown['evaluations'].append([a])
        scale=nonzero(width);shown['scales'].append(scale)
        scaled=LinearForms(c,scale,6)
        scaled_alpha=LinearForms(c,cmul24(scale,alpha),6) if alpha else None
        unscaled_alpha=LinearForms(c,alpha,6) if alpha else None
        mats=[]
        for j in range(first,D):
            cols=[columns(src) for src in ps[j]]
            mats.append([sum((v[k] for v in cols),[]) for k in range(12)])
        deltas=[];last=0
        for mask,z in terms+[(0,0)]:
            d=last^mask
            left=coeff(scaled,d,width)+(coeff(scaled_alpha,d,24) if alpha else [])
            right=coeff(unscaled_alpha,d,24) if alpha else []
            deltas.append((d,left,right));last=mask
        evals.append((first,mats,terms,deltas,offset,Q,[row(z,offset) for m,z in terms]))
    def move(bank,delta,left,right):
        d,lc,rc=delta
        for j,b in enumerate(lc):c.qc(bank+12*(j//12)+j%12,left,b)
        for j in bits(d&4095):c.qc(bank+D*12+j,right)
        for j,b in enumerate(rc):c.qc(bank+D*12+12+j,right,b)
    direct=0
    for first,mats,terms,deltas,offset,Q,rows in evals:
        shear(first,mats)
        for bank in (0,2*D*12):
            frame=None
            def change(new):
                nonlocal frame
                if frame is not None and new is not None and frame[0]==new[0]:
                    p=frame[0]
                    for j in bits(frame[1]^new[1]):c.qc(rout[p],rout[j])
                else:
                    for f in (frame,new):
                        if f is not None:
                            p,v=f
                            for j in bits(v^(1<<p)):c.qc(rout[p],rout[j])
                frame=new
            for (mask,z),delta,scatter in zip(terms,deltas,rows):
                move(bank,delta,tempA,tempB)
                if (z<<offset)>>57==0:
                    v=z<<offset;p=next(bits(v));change((p,v));c.ccx(tempA,tempB,rout[p]);direct+=1
                else:
                    change(None);c.ccx(tempA,tempB,prod)
                    for q,b in scatter:c.qc(prod,q,b)
                    c.hmr(prod,debt);c.cz(tempA,tempB,debt)
            change(None);move(bank,deltas[-1],tempA,tempB)
        shear(first,mats)
    for q in rout:c.qx(q)
    roots=[873,874];pool=list(range(875,900))
    def build(v,o):
        assert len(o)==len(v)-1
        c.ccx(v[0],v[1],o[0])
        for i in range(1,len(o)):c.ccx(o[i-1],v[i+1],o[i])
    def clean(v,o,guard=None):
        for i in range(len(o)-1,-1,-1):
            c.hmr(o[i],debt)
            if guard is not None:c.push(guard)
            c.cz(o[i-1] if i else v[0],v[i+1],debt)
            if guard is not None:c.pop()
    groups=[rout[:15],rout[15:31]]
    for v,r in zip(groups,roots):
        p=pool[:len(v)-2];build(v,p+[r]);clean(v[:-1],p)
    rest=roots+rout[31:];build(rest[:-2],pool);c.emit(48,pool[-1],rest[-2],rest[-1]);clean(rest[:-2],pool)
    for v,r in zip(groups,roots):
        c.hmr(r,phase)
        if diag:t=c.alloc(1)[0];c.copy([phase],[t]);shown['root_coins'].append(t)
        p=pool[:len(v)-3];c.push(phase);build(v[:-2],p);c.emit(48,p[-1],v[-2],v[-1]);c.pop()
        clean(v[:-2],p,phase);c.zero(phase)
    for q in rout:c.qx(q)
    ms=c.alloc(57)
    for q,b in zip(rout,ms):c.hmr(q,b)
    dual=ms+c.alloc(6)
    for b in dual[57:]:c.zero(b)
    for k,m in enumerate(ms):
        c.push(m)
        for j in range(6):c.cx(T[k+5-j],dual[57+j])
        c.pop()
    adj=LinearForms(c,dual,3)
    for first,mats,terms,deltas,offset,Q,rows in reversed(evals):
        coeffs=[adj.get(z<<offset) for m,z in terms];shear(first,mats)
        for bank in (0,2*D*12):
            for delta,b in zip(deltas,coeffs):move(bank,delta,tempA,tempB);c.cz(tempA,tempB,b)
            move(bank,deltas[-1],tempA,tempB)
        shear(first,mats)
    keep=set(T+shown['root_coins']+sum(shown['scales'],[])+sum((sum(v,[]) for v in shown['evaluations']),[])) if diag else set()
    for b in range(c.B):
        if b not in keep:c.zero(b)
    stats=Counter(t&127 for t,*_ in c.g)
    assert stats[49]==613 and stats[48]==3
    return c,shown,dict(qubits=900,instructions=len(c.g),bits=c.B,static_ccx=613,static_ccz=3,static_paid=616,
        direct_product_adds=direct,hmr=stats[80],retained_products=[96,96,39,36],quotient_width=63,hash_width=57,
        bound=probability_bound(),expected_executed_paid=602.5,full_decoder_verified=False)
