"""Exact radix-8 integer-residual InvSqrt phasing. Research, not submission."""
import argparse, hashlib, json, math, random, time
from pathlib import Path
from fractions import Fraction
import kickmix as km

MAX_X=3133452
P=35
R=54
Z=47
def ar(xs): return km.array(list(xs))

def build(radix_bits=3, precision=P, inplace=False, fused=False, sweep=False):
    assert 1<=radix_bits<=3 and 0<precision<=P
    cb=km.CircuitBuilder()
    x=list(cb.create_quantum_register(22,'x'))
    r=list(cb.alloc_qubits(R))
    z=list(cb.alloc_qubits(Z))
    flag=cb.alloc_qubits(1)[0]
    temp=[] if inplace else list(cb.alloc_qubits(R))
    stage_widths=[radix_bits]*(precision//radix_bits)
    if precision%radix_bits: stage_widths.append(precision%radix_bits)
    cb.x(r[0])
    records=[]
    k=0
    def accum(src, coefficient, dst, subtract, ctrl=True):
        op=cb.isub if subtract else cb.iadd
        for n in range(coefficient.bit_length()):
            if coefficient>>n&1 and n<len(dst) and src:
                op(ar(src[:len(dst)-n]),target=ar(dst[n:]),control=ctrl)
    def tt(xbits,k,s,d,rsh,zprev,undo,ctrl=True):
        # Some shifts of zprev can be omitted where the omitted high bits
        # are known zero, and modular subtraction is valid on the legal range.
        zprev=zprev[:k+11] if k else []
        terms=[(xbits,d*d),(zprev,2*(1<<s)*d)]
        if undo: terms.reverse()
        for src,c in terms: accum(src,c,rsh,undo,ctrl)
    def select(k,s,digs,rsh,zprev):
        # Binary digits equal XOR of endpoint edge masks d xor (d-1).
        # All seven comparisons act on the SAME previous carry state.
        L=min(R,max(min(2*k+1,max(k+12,22)+1)+2*s,23+2*s,k+11+2*s+2))
        if sweep:
            assert inplace
            Ls=L+1
            assert Ls<=R
            zs=zprev[:k+11] if k else []
            sign=rsh[L]
            for d in range(1,1<<s):
                accum(x,2*d-1,rsh[:Ls],True)
                accum(zs,1<<(s+1),rsh[:Ls],True)
                for i in range(s):
                    if (d^(d-1))>>i&1:
                        cb.x(digs[i])
                        cb.cx(sign,digs[i])
            # Telescoping sum of trial thresholds; one inverse, not seven.
            tt(x,k,s,(1<<s)-1,rsh[:Ls],zprev,False)
            return
        for d in range(1,1<<s):
            if inplace:
                # One guard bit keeps the true subtraction sign. Its quantum
                # value directly controls the output XORs, without a flag.
                Ls=L+1
                assert Ls<=R
                tt(x,k,s,d,rsh[:Ls],zprev,True)
                sign=rsh[L]
                for i in range(s):
                    if (d^(d-1))>>i&1:
                        cb.x(digs[i])
                        cb.cx(sign,digs[i])
                tt(x,k,s,d,rsh[:Ls],zprev,False)
            else:
                tt(x,k,s,d,temp[:L],zprev,False)
                cb.flip_if_greater_than(ar(rsh[:L]),ar(temp[:L]),target=flag,or_equal=True)
                for i in range(s):
                    if (d^(d-1))>>i&1:cb.cx(flag,digs[i])
                cb.flip_if_greater_than(ar(rsh[:L]),ar(temp[:L]),target=flag,or_equal=True)
                tt(x,k,s,d,temp[:L],zprev,True)
    def upd(k,s,digs,rsh,zprev,zsh,reverse):
        if fused:
            zs=zprev[:k+11] if k else []
            def dz(back):
                for j,bit in enumerate(digs): accum(x,1<<j,zsh,back,bit)
            if reverse: dz(True)
            # d*z is a sum of three shifts; d^2 bits are 3-bit ANFs.
            # All these shifts share the same registers, not 7 branches.
            for j,bit in enumerate(digs): accum(zs,1<<(s+1+j),rsh,not reverse,bit)
            for j in range(2*s):
                anf=[(d*d>>j)&1 for d in range(1<<s)]
                for v in range(s):
                    for n in range(1<<s):
                        if n>>v&1: anf[n]^=anf[n^(1<<v)]
                terms=[[digs[v] for v in range(s) if n>>v&1] for n in range(1<<s) if anf[n]]
                if not terms: continue
                for cc in terms: cb.multi_controlled_x(cc,flag)
                accum(x,1<<j,rsh,not reverse,flag)
                for cc in reversed(terms): cb.multi_controlled_x(cc,flag)
            if not reverse: dz(False)
            return
        for d in range(1,1<<s):
            cb.flip_if_equal(ar(digs),d,target=flag)
            if reverse: accum(x,d,zsh,True,flag)
            tt(x,k,s,d,rsh,zprev,not reverse,flag)
            if not reverse: accum(x,d,zsh,False,flag)
            cb.flip_if_equal(ar(digs),d,target=flag)
    # Out-of-range x=0 unconstrained, and x=1 saturates by one ULP.
    for j,s in enumerate(stage_widths):
        # Left-shift without quantum gates: rotate logical allocation names,
        # pulling known-zero high bits around to the low end.
        rsh=r[-2*s:]+r[:-2*s]; zsh=z[-s:]+z[:-s]
        digs=list(cb.alloc_qubits(s))
        select(k,s,digs,rsh,z)
        for i,w in enumerate(digs):
            pow_n=k+s-i-1
            cb.z_pow(w,Fraction(1,2**pow_n))
        if j!=len(stage_widths)-1:
            upd(k,s,digs,rsh,z,zsh,False)
        records.append((j,k,s,digs,rsh,z,zsh))
        r,z=rsh,zsh;k+=s
    for j,k,s,digs,rsh,zprev,zsh in reversed(records):
        if j!=len(stage_widths)-1:
            upd(k,s,digs,rsh,zprev,zsh,True)
        select(k,s,digs,rsh,zprev)
        cb.free(ar(digs))
    cb.x(records[0][4][2*stage_widths[0]])
    return cb.finish_circuit()

def test(c, precision, seed=1729, n=4096):
    rng=random.Random(seed)
    vals={1,2,3,4,MAX_X,MAX_X-1}
    for k in range(1,22):
        for d in (-1,0,1):
            x=(1<<k)+d
            if 1<=x<=MAX_X: vals.add(x)
    for p in (1,2,3,4,5,25,127,255,511,1022,1700,1769,1770):
        for d in (-1,0,1):
            x=p*p+d
            if 1<=x<=MAX_X: vals.add(x)
    vals=sorted(vals)+[rng.randrange(1,MAX_X+1) for _ in range(n)]
    worst=0; bad=[]; stats=None
    for off in range(0,len(vals),1024):
        xs=vals[off:off+1024]
        sim=km.Simulator(batch_size=len(xs), counting_operations=True, seed=seed+off); sim.use_same_registers_as(c)
        inp_x=[sum(((x>>i)&1)<<j for j,x in enumerate(xs)) for i in range(22)]
        sim.write_across_shots('x',inp_x)
        sim.do(c)
        aux=sim.read_across_shots([km.q(i) for i in range(22,c.num_qubits)],out=int)
        assert not any(aux), (off,[i for i,v in enumerate(aux) if v][:20])
        assert sim.read_across_shots('x',out=int)==inp_x,off
        if stats is None:
            q=sim.operation_statistics(); stats=dict(executed_toffoli=q.num_toffoli_like,executed_t_like=q.num_t_like,lanes=len(xs),executed_paid_mean=(q.num_toffoli_like+q.num_t_like/4)/len(xs),width_times_executed_paid=c.num_qubits*(q.num_toffoli_like+q.num_t_like/4)/len(xs),rotation_hist=dict(q.z_pow_clifford_hierarchy_counts))
        for i,x in enumerate(xs):
            expected=Fraction(2*min((1<<precision)-1, math.isqrt((1<<(2*precision))//x)),1<<precision)
            got=sim.read_shot_phase(i)
            if (got-expected)%2: bad.append((x,str(got),str(expected)))
            delta=abs((float(got)-2/math.sqrt(x)+1)%2-1)
            worst=max(worst,delta/(2**-23/math.sqrt(x)))
    assert not bad,(len(bad),bad[:10])
    return dict(shots=len(vals),restoration_mismatches=0,exact_dyadic_phase_mismatches=0,
                worst_normalized_error=worst, executed_operations_first_batch=stats)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--radix-bits',type=int,default=3);ap.add_argument('--precision',type=int,default=35)
    ap.add_argument('--inplace',action='store_true');ap.add_argument('--sweep',action='store_true');ap.add_argument('--fused-update',action='store_true');ap.add_argument('--n',type=int,default=4096);ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args();ts=time.monotonic();c=build(a.radix_bits,a.precision,a.inplace,a.fused_update,a.sweep)
    a.out.mkdir(parents=True,exist_ok=True);p=a.out/'invsqrt.kmb';c.to_file(p,'kmb')
    a.out.joinpath('preflight.json').write_text(json.dumps(dict(radix=1<<a.radix_bits,inplace_trial=a.inplace,fused_update=a.fused_update,sweep=a.sweep,precision=a.precision,q=c.num_qubits,ops=len(c),bits=c.num_bits,
                 sha256=hashlib.sha256(p.read_bytes()).hexdigest(),file_bytes=p.stat().st_size,operation_statistics=repr(c.operation_statistics())),indent=2)+'\n')
    c=km.Circuit.from_file(p); result=json.loads(a.out.joinpath('preflight.json').read_text())
    result.update(test(c,a.precision,n=a.n));result['elapsed_seconds']=time.monotonic()-ts
    a.out.joinpath('receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()

