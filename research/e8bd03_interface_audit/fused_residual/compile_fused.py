"""Rank99/42 + Toeplitz adjoint + conditional measurement-phase transport.

Same AB+CD predicate and sampler as pinned PR384. No new tensor rank claim.
All input polynomials remain live. This is a 900Q detector component only.
"""
from collections import Counter
from primitives import *
from donor_mixed import rank99,DEL,m24


def route(terms,width=12):
    todo=set(range(len(terms)));last=0;out=[]
    while todo:
        k=min(todo,key=lambda k:(((terms[k][0]^last)&((1<<width)-1)).bit_count(),
                                (terms[k][0]^last).bit_count(),k))
        todo.remove(k);out.append(terms[k]);last=terms[k][0]
    return out

class FusedCircuit(Circuit):
    def __init__(self):
        super().__init__();self.mul_scratch=None;self.classical_mults=0;self.squares=0
    def clmul(self,a,b,t):
        assert not set(t)&set(a+b)
        for x in t:self.zero(x)
        if a==b:
            self.squares+=1
            for i,x in enumerate(a):
                for j in bits(mul(1<<i,1<<i)):self.cx(x,t[j])
            return
        self.classical_mults+=1
        if self.mul_scratch is None:self.mul_scratch=self.alloc(2)
        left,right=self.mul_scratch
        self.zero(left);self.zero(right);last=0
        for mask,z in route(TERMS):
            for j in bits(last^mask):self.cx(a[j],left);self.cx(b[j],right)
            self.push(left)
            for j in bits(z):self.cx(right,t[j])
            self.pop();last=mask
        for j in bits(last):self.cx(b[j],right);self.cx(a[j],left)

class LinearForms:
    """Exact block-shared XOR synthesis; every output carries a mask certificate."""
    def __init__(self,c,inputs,block=6):
        self.c=c;self.inputs=list(inputs);self.block=block
        self.cache={1<<j:b for j,b in enumerate(inputs)}
        self.masks={b:1<<j for j,b in enumerate(inputs)};self.requests=0
    def xor2(self,a,b,mask):
        assert self.masks[a]^self.masks[b]==mask
        t=self.c.alloc(1)[0];self.c.zero(t);self.c.cx(a,t);self.c.cx(b,t)
        self.cache[mask]=t;self.masks[t]=mask;return t
    def subset(self,mask):
        if mask in self.cache:return self.cache[mask]
        low=mask&-mask
        return self.xor2(self.subset(mask^low),self.cache[low],mask)
    def get(self,mask):
        self.requests+=1
        assert 0<=mask<1<<len(self.inputs)
        if mask in self.cache:return self.cache[mask]
        if not mask:
            t=self.c.alloc(1)[0];self.c.zero(t);self.cache[0]=t;self.masks[t]=0;return t
        parts=[]
        for start in range(0,len(self.inputs),self.block):
            sub=mask&(((1<<self.block)-1)<<start)
            if sub:parts.append(self.subset(sub))
        if len(parts)==1:return parts[0]
        t=self.c.alloc(1)[0];self.c.zero(t)
        got=0
        for b in parts:self.c.cx(b,t);got^=self.masks[b]
        assert got==mask
        self.cache[mask]=t;self.masks[t]=got;return t

def make(diag=False,*,conditional_debt=True,block=7,matrix_block=2,cm_block=6,adjoint_block=3):
    assert all(1<=b<=12 for b in (block,matrix_block,cm_block,adjoint_block))
    c=FusedCircuit();T=c.random(R+W-1);shown=[T]
    debt=c.alloc(1)[0];phase=c.alloc(1)[0];zero=c.alloc(1)[0]
    rout=list(range(816,816+R));tempA,tempB,prod=871,872,873
    rowmap=LinearForms(c,T,block);specs=[]
    for i in range(4):
        ext=i<2;offset=24*i if ext else 48+12*(i-2)
        terms=route(rank99 if ext else TERMS)
        rows=[]
        for mask,z in terms:
            rows.append([rowmap.get(sum(1<<(k+W-1-(offset+j)) for j in bits(z))) for k in range(R)])
        specs.append((ext,offset,terms,rows))
    def const(v):a=c.alloc(12);c.const(a,v);return a
    def nonzero():
        h=c.random(12);h2=c.random(12);c.one(zero)
        for x in h:c.clearif(x,zero)
        c.push(zero);c.copy(h2,h);c.pop();c.one(zero)
        for x in h:c.clearif(x,zero)
        c.setif(zero,h[0]);return h
    def power_ext(h,l):
        sa,sb,ab,q=[c.alloc(12) for _ in range(4)]
        for t in sa+sb:c.zero(t)
        for i in range(12):
            for j in bits(mul(DEL,mul(1<<i,1<<i))):c.cx(h[i],sa[j])
            for j in bits(mul(1<<i,1<<i)):c.cx(l[i],sb[j])
        c.clmul(h,l,ab);c.copy(sa,q)
        for a,b,d in zip(sb,ab,q):c.cx(a,d);c.cx(b,d)
        ps=[(const(1),const(0)),(const(0),const(1)),(q,h)]
        for j in range(3,D):
            u,v=ps[-1];a,b=c.alloc(12),c.alloc(12);c.clmul(q,v,a);c.clmul(h,v,b)
            for x,y in zip(u,b):c.cx(x,y)
            ps.append((a,b))
        return ps
    def shear(first,mats):
        for bank in range(4):
            s=bank*D*12
            for j,mat in enumerate(mats,first):
                for i,col in enumerate(mat):
                    for k,b in enumerate(col):c.qc(s+12*j+i,s+k,b)
    evals=[];cm_certificates=0;matrix_forms=0
    matrix_cache={}
    def linear_columns(src):
        nonlocal matrix_forms
        key=tuple(src)
        if key not in matrix_cache:
            forms=LinearForms(c,src,matrix_block)
            matrix_cache[key]=[[forms.get(sum(1<<i for i in range(12)
                if mul(1<<i,1<<k)>>j&1)) for j in range(12)] for k in range(12)]
            matrix_forms+=len(forms.cache)
        return matrix_cache[key]
    for ext,offset,terms,rows in specs:
        if ext:
            h=nonzero();l=c.random(12);shown.extend([h,l]);ps=power_ext(h,l);first=2
            cmap=LinearForms(c,l+h,cm_block)
            def cm(mask):
                nonlocal cm_certificates
                result=[]
                for k in range(12):
                    form=0
                    for j in range(12):
                        image=mul(1<<j,1<<k)
                        if (image&(mask&4095)).bit_count()&1:form^=1<<j
                        if (image&(mask>>12)).bit_count()&1:form^=1<<(12+j)
                    result.append(cmap.get(form));cm_certificates+=1
                return result
        else:
            a=c.random(12);shown.append(a);ps=[(const(1),),(a,)];first=1
            for j in range(2,D):v=c.alloc(12);c.clmul(ps[-1][0],a,v);ps.append((v,))
            cm=lambda mask:[]
        mats=[]
        for j in range(first,D):
            columns=[linear_columns(src) for src in ps[j]]
            mat=[sum((cols[k] for cols in columns),[]) for k in range(12)]
            mats.append(mat)
        deltas=[];last=0
        for mask,z in terms:deltas.append((last^mask,cm(last^mask)));last=mask
        deltas.append((last,cm(last)))
        def move(bank,delta,dyn,t):
            for j in bits(delta&4095):c.qc(bank+j,t)
            for j,b in enumerate(dyn):c.qc(bank+12+j,t,b)
        evals.append((first,mats,terms,deltas,offset,rows))
    # Draw all four evaluation points before any product HMR, exactly as donor.
    for first,mats,terms,deltas,offset,rows in evals:
        shear(first,mats)
        for k in (0,2):
            a,b=k*D*12,(k+1)*D*12
            for (delta,dyn),row in zip(deltas,rows):
                move(a,delta,dyn,tempA);move(b,delta,dyn,tempB)
                c.ccx(tempA,tempB,prod)
                for t,x in zip(rout,row):c.qc(prod,t,x)
                c.hmr(prod,debt);c.cz(tempA,tempB,debt)
            delta,dyn=deltas[-1];move(b,delta,dyn,tempB);move(a,delta,dyn,tempA)
        shear(first,mats)
    for q in rout:c.qx(q)
    scratch=list(range(871,900));root=scratch[0];pool=scratch[1:]
    def build(v,o):
        assert len(v)==len(o)+1
        c.ccx(v[0],v[1],o[0])
        for i in range(1,len(o)):c.ccx(o[i-1],v[i+1],o[i])
    def clean(v,o,guard=None):
        for i in range(len(o)-1,-1,-1):
            c.hmr(o[i],debt)
            if guard is not None:c.push(guard)
            c.cz(o[i-1] if i else v[0],v[i+1],debt)
            if guard is not None:c.pop()
    first=rout[:25];p=pool[:23];build(first,p+[root]);clean(first[:-1],p)
    rest=[root]+rout[25:];build(rest[:-2],pool);c.emit(48,pool[-1],rest[-2],rest[-1]);clean(rest[:-2],pool)
    observer=None
    if conditional_debt:
        c.hmr(root,phase)
        if diag:
            observer=c.alloc(1)[0];c.copy([phase],[observer])
        c.push(phase);build(first[:-2],p[:-1]);c.emit(48,p[-2],first[-2],first[-1]);c.pop()
        c.hmr(p[-1],debt)  # Preserve the omitted temporary's private RNG site.
        clean(first[:-2],p[:-1],phase);c.zero(phase)
    else:
        build(first[:-1],p);c.hmr(root,debt);c.cz(p[-1],first[-1],debt);clean(first[:-1],p)
    for q in rout:c.qx(q)
    ms=c.alloc(R)
    for q,b in zip(rout,ms):c.hmr(q,b)
    dual=c.alloc(W)
    for b in dual:c.zero(b)
    for i,m in enumerate(ms):
        c.push(m)
        for j,b in enumerate(dual):c.cx(T[i+W-1-j],b)
        c.pop()
    adjoint=LinearForms(c,dual,adjoint_block)
    for first,mats,terms,deltas,offset,rows in reversed(evals):
        coeff=[adjoint.get(z<<offset) for mask,z in terms]
        shear(first,mats)
        for k in (0,2):
            a,b=k*D*12,(k+1)*D*12
            for (delta,dyn),m in zip(deltas,coeff):
                move(a,delta,dyn,tempA);move(b,delta,dyn,tempB);c.cz(tempA,tempB,m)
            delta,dyn=deltas[-1];move(b,delta,dyn,tempB);move(a,delta,dyn,tempA)
        shear(first,mats)
    keep=set(x for a in shown for x in a) if diag else set()
    if observer is not None:keep.add(observer)
    for b in range(c.B):
        if b not in keep:c.zero(b)
    stats=Counter(t&127 for t,*_ in c.g)
    assert stats[49]+stats[48]==640
    assert stats[49]==(638 if conditional_debt else 639)
    assert stats[80]==916
    info=dict(qubits=Q,instructions=len(c.g),bits=c.B,static_ccx=stats[49],static_ccz=stats[48],
              xor_block_sizes=dict(toeplitz_rows=block,field_matrices=matrix_block,
                                   extension_forms=cm_block,adjoint_forms=adjoint_block),
              static_paid=640,hmr=stats[80],conditional_debt=conditional_debt,
              root_coin_observer=observer,row_requests=rowmap.requests,row_linear_forms=len(rowmap.cache),
              cm_coefficient_checks=cm_certificates,adjoint_linear_forms=len(adjoint.cache),
              matrix_linear_forms=matrix_forms,
              classical_rank42_multiplications=c.classical_mults,linear_squares=c.squares)
    return c,shown,info


if __name__=='__main__':
    import argparse,json
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--keep-sampler',action='store_true',help='Diagnostic sampler/coin outputs')
    p.add_argument('--unconditional',action='store_true')
    args=p.parse_args()
    c,shown,info=make(args.keep_sampler,conditional_debt=not args.unconditional)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    info['sha256']=c.write(args.out)
    print(json.dumps(info,indent=2))
