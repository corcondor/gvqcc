"""Exact linear value correction from independent residual seed wires."""
import json
import random
from importlib.metadata import version
import numpy as np
import kickmix as km
from bridge import H,H15,extend,mul

def add_const(out,c,source,target):
    for i in range(12):
        image=mul(c,1<<i)
        for j in range(12):
            if image>>j&1: out.append(f"CX q{source+i} q{target+j}")

def grouped(h, width):
    """Group columns by co-occurrence, synthesize mask classes in place."""
    d=len(h)-1
    cols=[]
    for i in range(d):
        coeff=extend([int(k==i) for k in range(d)],h,70)
        for bit in range(12):
            cols.append(sum(mul(c,1<<bit)<<(12*j) for j,c in enumerate(coeff)))
    out=[]
    todo=set(range(12*d))
    def masks(group):
        buckets={}
        for t in range(840):
            m=sum(((cols[g]>>t)&1)<<j for j,g in enumerate(group))
            if m: buckets.setdefault(m,[]).append(t)
        return buckets
    while todo:
        first=max(sorted(todo),key=lambda i:cols[i].bit_count())
        todo.remove(first)
        group=[first]
        covered=cols[first]
        for _ in range(min(width-1,len(todo))):
            i=max(sorted(todo),key=lambda i:(cols[i]&covered).bit_count())
            group.append(i);todo.remove(i);covered|=cols[i]
        buckets=masks(group)
        for pivot,g in enumerate(group):
            visit=set(m^(1<<pivot) for m in buckets if m&-m==1<<pivot)
            current=0
            while visit:
                new=min(visit,key=lambda m:((m^current).bit_count(),m))
                for j,s in enumerate(group):
                    if (new^current)>>j&1:out.append(f"CX q{840+s} q{840+g}")
                for t in buckets[new^(1<<pivot)]:out.append(f"CX q{840+g} q{t}")
                visit.remove(new);current=new
            for j,s in enumerate(group):
                if current>>j&1:out.append(f"CX q{840+s} q{840+g}")
    return out

def schedule(h, method):
    d=len(h)-1
    if method=='direct':
        out=[]
        for i in range(d):
            coeff=extend([int(k==i) for k in range(d)],h,70)
            for j,c in enumerate(coeff):add_const(out,c,840+12*i,12*j)
        return out
    if method=='grouped':
        return min((grouped(h,k) for k in range(2,8)),key=len)
    assert method=='chart'
    forward=[]
    for i in range(69,d-1,-1):
        for j,c in enumerate(h[:-1]):add_const(forward,c,12*(i-d+j),12*i)
    return forward+[f"CX q{840+i} q{i}" for i in range(12*d)]+forward[::-1]

def run():
    assert version('kickmix')=='1.0.0'
    rng=random.Random(20261129)
    rows=[]
    for h,q in ((H,900),(H15,936)):
        d=len(h)-1
        batch=512
        x=np.array([[rng.randrange(4096) for _ in range(70)] for _ in range(batch)])
        seeds=np.array([[rng.randrange(4096) for _ in range(d)] for _ in range(batch)])
        delta=np.array([extend(list(map(int,a)),h,70) for a in seeds])
        unrelated=np.array([[rng.randrange(2) for _ in range(q-12*(70+d))] for _ in range(batch)],dtype=bool)
        def pack(a):return ((a[:,:,None]>>np.arange(12))&1).reshape(len(a),-1).astype(bool)
        inputs=np.column_stack((pack(x),pack(seeds),unrelated)).T
        expected=np.column_stack((pack(x^delta),pack(seeds),unrelated)).T
        for method in ['direct','chart','grouped']:
            body=schedule(h,method)
            # Preserve the declared width by including a named full-width register.
            kmx='APPEND_TO_REGISTER q'+str(q-1)+' r0\nREGISTER r0\n'+'\n'.join(body)
            c=km.Circuit(kmx)
            assert c.num_qubits==q
            sim=km.Simulator(batch_size=batch,seed=118,counting_operations=True,debug_print=False)
            sim.use_same_registers_as(c)
            qr=km.array([km.q(i) for i in range(q)])
            sim.write_across_shots(qr,inputs)
            sim.do(c)
            assert np.array_equal(sim.read_across_shots(qr),expected)
            assert not sim.read_phase_flipped_across_shots().any()
            assert sim.operation_statistics().num_toffoli_like==0
            basis=np.eye(q,dtype=bool)
            answer=basis.copy()
            for word in range(d):
                for bit in range(12):
                    u=[0]*d
                    u[word]=1<<bit
                    delta=extend(u,h,70)
                    answer[:840,840+word*12+bit]^=pack(np.array([delta]))[0]
            bs=km.Simulator(batch_size=q,seed=119,debug_print=False)
            bs.use_same_registers_as(c);bs.write_across_shots(qr,basis);bs.do(c)
            assert np.array_equal(bs.read_across_shots(qr),answer)
            assert not bs.read_phase_flipped_across_shots().any()
            rows.append(dict(h_order=d,method=method,qubits=q,shots=batch,basis_cases=q,
                             cx=len(body),paid=0,mismatches=0))
    return rows
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
