# SPDX-License-Identifier: Apache-2.0
"""Actual PyPI KickMix 1.0.0 KMB roundtrip and verification (not DQI official scoring)."""
import sys,json,importlib.metadata
from pathlib import Path
import numpy as np
import kickmix as km
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/x) for x in ('qv2_889_trace_lifetime','qv2_889_score_frontier','qv2_889_batched_norm','qv2_889_restricted19')]
import phase as P
import mixed_trace_adapter as M
import native_trace as N
from frontier_native import open_cache,complete
from retained_core import field_maps
TERMS=[(25,25,42),(56,56,9),(33,33,35),(23,23,13),(32,32,14),(55,55,3),(29,29,34),(30,30,16),(3,3,50),(19,19,62),(6,6,22),(21,21,40),(28,28,23),(48,48,18),(44,44,5)]
def bits(values,n):
    return ((np.asarray(values,dtype=np.uint64)[None,:]>>np.arange(n,dtype=np.uint64)[:,None])&1).astype(bool)
def allq(c):return km.array([km.q(i) for i in range(c.num_qubits)])
def sim(c,seed,amount):
    s=km.Simulator(batch_size=amount,debug_print=False,counting_operations=True,seed=seed);s.use_same_registers_as(c);return s
def save(c,name):
    c.to_file(name+'.kmb',format='kmb')
    return km.Circuit.from_file(name+'.kmb',format='kmb')
def trace_test(label,emit,k):
    b=km.CircuitBuilder();n=b.create_quantum_register(6,'source');m=b.create_classical_register(6,'mask');emit(b,km,n,m);c=save(b.finish_circuit(),label)
    assert c.num_qubits==6+k and c.operation_statistics().num_toffoli_like==k
    out=[]
    for seed in (517111,517113):
        paid=0
        for first in range(0,4096,256):
            xs=[i%64 for i in range(first,first+256)];ms=[i//64 for i in range(first,first+256)]
            qv=bits(xs,6);mv=bits(ms,6);s=sim(c,seed+first,256)
            s.write_across_shots(n,qv);s.write_across_shots(m,mv);s.do(c)
            assert np.array_equal(s.read_across_shots(n),qv) and np.array_equal(s.read_across_shots(m),mv)
            assert not s.read_across_shots(allq(c))[6:].any()
            want=np.array([P.parity(t&P.INV[x]) for x,t in zip(xs,ms)],dtype=bool)
            assert np.array_equal(s.read_phase_flipped_across_shots(),want)
            paid+=s.operation_statistics().num_toffoli_like
        assert paid==k*4032
        out.append(dict(seed=seed,checks=4096,paid_sum=paid,mean_paid=paid/4096,errors=0))
    return dict(width=c.num_qubits,static_paid=k,panels=out)
def linxor(b,a,d,cs,mask=None):
    for j,v in enumerate(cs):
        for i in range(len(d)):
            if v>>i&1:
                if mask is None:b.cx(a[j],d[i])
                else:b.push_condition(mask[i]);b.z(a[j]);b.pop_condition()
def product(b,a,d,t,mask=None):
    a=list(a);d=list(d);t=list(t)
    for l,r,v in TERMS:
        def chart(q,m):
            p=(m&-m).bit_length()-1;ops=[(q[i],q[p]) for i in range(6) if i!=p and m>>i&1]
            for x,y in ops:b.cx(x,y)
            return q[p],ops
        u,aa=chart(a,l);w,dd=chart(d,r)
        if mask is None:
            ts=[t[i] for i in range(6) if v>>i&1];z=ts[0]
            for x in ts[1:]:b.cx(z,x)
            b.ccx(u,w,z)
            for x in reversed(ts[1:]):b.cx(z,x)
        else:
            for i in range(6):
                if v>>i&1:b.push_condition(mask[i]);b.cz(u,w);b.pop_condition()
        for x,y in reversed(dd):b.cx(x,y)
        for x,y in reversed(aa):b.cx(x,y)
def norm(b,s,n,mask=None):
    a=list(s[:6]);d=list(s[6:]);linxor(b,a,n,[P.mul(1<<i,1<<i) for i in range(6)],mask)
    linxor(b,d,n,[P.mul(32,P.mul(1<<i,1<<i)) for i in range(6)],mask);product(b,a,d,n,mask)
def full_test(label,close,static):
    # Native four-word norm closure using exact #506 opening and #514 or mixed retirement.
    b=km.CircuitBuilder();src=b.create_quantum_register(12,'source');payload=b.create_quantum_register(24,'payload')
    n=b.alloc_qubits(6);norm(b,src,n)
    to,fr=field_maps(km);N.linear(b,n,fr) # canonical -> native GF64
    iv,ticket=open_cache(b,km,n,0)
    # iv is native, convert to polynomial chart for the verified 15-term multiplier.
    N.linear(b,iv,to);tmp=b.alloc_qubits(6);debts=[]
    for i in range(4):
        w=payload[6*i:6*i+6];product(b,w,iv,tmp);b.swap(w,tmp)
        m=b.alloc_bits(6);b.hmr(tmp,m);debts.append(m)
    b.free(tmp);N.linear(b,iv,fr);close(b,km,n,iv,ticket);N.linear(b,n,to)
    for i,m in enumerate(debts):
        product(b,payload[6*i:6*i+6],n,n,m);b.free(m)
    m=b.alloc_bits(6);b.hmr(n,m);norm(b,src,n,m);b.free(m);b.free(n)
    c=save(b.finish_circuit(),label);assert c.operation_statistics().num_toffoli_like==static and c.num_qubits<=54
    panels=[]
    for seed in (517211,517223):
        total=0
        for start in range(0,102400,256):
            ii=range(start,min(start+256,102400));ss=[i//25 for i in ii];kk=[i%25 for i in ii]
            val=[];want=[]
            for x,k in zip(ss,kk):
                a,d=x&63,x>>6;nv=P.mul(a,a)^P.mul(a,d)^P.mul(32,P.mul(d,d))
                v=0 if not k else P.mul(nv,1<<((k-1)%6))<<(6*((k-1)//6))
                val.append(v);want.append((1<<(k-1)) if k and nv else 0)
            qv=bits(ss,12);pv=bits(val,24);s=sim(c,seed+start,len(ss));s.write_across_shots(src,qv);s.write_across_shots(payload,pv);s.do(c)
            assert np.array_equal(s.read_across_shots(src),qv)
            assert np.array_equal(s.read_across_shots(payload),bits(want,24))
            assert not s.read_across_shots(allq(c))[36:].any() and not s.read_phase_flipped_across_shots().any()
            total+=s.operation_statistics().num_toffoli_like
        panels.append(dict(seed=seed,checks=102400,paid_sum=total,mean_paid=total/102400,errors=0))
    return dict(width=c.num_qubits,static_paid=static,panels=panels)
if __name__=='__main__':
    assert importlib.metadata.version('kickmix')=='1.0.0'
    reports={}
    for label,em,k in [('trace6',N.emit_phase,6),('trace4',M.emit_phase,4)]:reports[label]=trace_test(label,em,k)
    for label,close,k in [('closing6',N.close_cache,100),('closing4',M.close_cache,98)]:reports[label]=full_test(label,close,k)
    assert all(a['mean_paid']>b['mean_paid'] for a,b in zip(reports['closing6']['panels'],reports['closing4']['panels']))
    Path('native_receipt.json').write_text(json.dumps(reports,indent=2)+'\n');print(json.dumps(reports,indent=2))
