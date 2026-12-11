"""Fixed exponent/segment: generate Δ, phase without product, erase Δ."""
import math,json,hashlib
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import kickmix as km
from product_phase import params
def ar(x):return km.array(list(x))

def expect(p):
    assert p['p']==1
    j=p['j']; i=np.arange(65536,dtype=np.int64);d=i-32768
    x=2097152+j*65536+i; ref=1/np.sqrt(x);tol=ref*2.**-24
    _,a=params(1,j)
    w=sum(s*(d>>k) for s,k in p['slopes'])+np.take(p['table'],i>>(16-p['r']))
    best=None
    for cut in range(15):
        approx=np.zeros(len(i))
        for q in range(16):
            for z in range(min(cut-q,p['w'])):
                u=(d>>q)&1; v=(w>>z)&1
                scale=(-1 if (q==15)^(z==p['w']-1) else 1)*(1<<(q+z))
                approx+=scale*(.5*(u+v)-.25-u*v)
        y=(a[0]+d*a[1]*2.**-21+(d*w+approx)*2.**(-21-p['F']))/1024
        er=abs(y-ref)
        if (er/tol).max()<=.975:best=(cut,w,y,ref,tol)
    assert best
    return best

def unand(cb,a,b,q,coin):
    cb.hmr(q,coin);cb.push_condition(coin);cb.cz(a,b);cb.pop_condition()
def lookup(cb,adr,dst,workspace,table,coin):
    # Coherent unary trie with HMR erasure. Last level uses a dirty
    # target as a multi-target XOR pivot, avoiding one clean work wire.
    assert len(workspace)>=len(adr)-2
    def descend(depth,ctrl,k):
        bit=adr[depth]
        for s in (0,1):
            if not s:cb.x(bit)
            h=k*2+s
            if depth==len(adr)-1:
                targets=[b for i,b in enumerate(dst) if table[h]>>i&1]
                if targets:
                    a=targets[0]
                    for b in targets[1:]:cb.cx(a,b)
                    cb.ccx(ctrl,bit,a)
                    for b in targets[1:]:cb.cx(a,b)
            else:
                anc=workspace[depth-1]
                cb.ccx(ctrl,bit,anc);descend(depth+1,anc,h);unand(cb,ctrl,bit,anc,coin)
            if not s:cb.x(bit)
    cb.x(adr[0]);descend(1,adr[0],0);cb.x(adr[0]);descend(1,adr[0],1)

def add_unsigned(cb,xs,delta,s,sign):
    # W-bit accumulator, smaller offset. Pad with arbitrary dirty
    # wires from the untouched low prefix; subtract their contribution
    # on the upper suffix, so the source is restored and effect exact.
    a=list(xs[s:16]);n=len(delta)
    if len(a)>=n:
        (cb.iadd if sign==1 else cb.isub)(ar(a[:n]),target=ar(delta));return
    m=len(a);d=xs[:n-m]
    assert not set(a)&set(d)
    if sign==1:
        cb.iadd(ar(a+d),target=ar(delta))
        cb.isub(ar(d),target=ar(delta[m:]))
    else:
        cb.iadd(ar(d),target=ar(delta[m:]))
        cb.isub(ar(a+d),target=ar(delta))

def phase(cb,d,z,opts,cut):
    p,j=opts['p'],opts['j']; f=opts['F'];_,a=params(p,j)
    c=len(z);k=10
    total=[F() for _ in range(16+c)]
    for i in range(16):
        total[i]+=F(a[1])*F(2)**(1+i-21-k)*(-1 if i==15 else 1)
    off=F(a[0])*F(2)**(-k)
    cb.x(d[-1])
    for i in range(16):
        for j in range(c):
            W=F(2)**(i+j-21-f-k)*(-1 if (i==15)^(j==c-1) else 1)
            total[i]+=W;total[16+j]+=W # half-turns: coefficient of a,b
            if i+j<cut:off-=W/4
            else:
                cb.cx(d[i],z[j]);cb.z_pow(z[j],-W);cb.cx(d[i],z[j])
    for q,a in zip(d+z,total):
        if a:cb.z_pow(q,a)
    cb.x(d[-1])
    return off

def build(opts,cut,kind):
    cb=km.CircuitBuilder();cb.set_max_qubits(34)
    x=list(cb.alloc_qubits(22));new=list(cb.alloc_qubits(12))
    j=opts['j'];g=opts['guard'];w=opts['w']
    coin=cb.alloc_bits(1)[0]
    for i in range(16,22):
        if ((2097152+j*65536)>>i)&1:cb.x(x[i])
    # All 6 high bits are fixed zeros now. Reuse g of those for delta guards.
    d=x[16:16+g]+new
    work=x[16+g:22]
    assert len(d)==w
    base=-sum(s*(1<<(15-k)) for s,k in opts['slopes'])
    table=[(t+base)&((1<<w)-1) for t in opts['table']]
    addr=list(reversed(x[16-opts['r']:16]))
    if kind=='tree':load=lambda:lookup(cb,addr,d,work,table,coin)
    else:
        # Independent binary-predicate control, same constant table. The app
        # decomposes each address with 1..4 recycled known-chart wires.
        def load():
            cb.free(ar(work))
            for u,t in enumerate(table):
                if not t:continue
                neg=[q for l,q in enumerate(addr) if not (u>>(len(addr)-1-l))&1]
                for q in neg:cb.x(q)
                tar=[q for k,q in enumerate(d) if (t>>k)&1]
                anchor=tar[0]
                for q in tar[1:]:cb.cx(anchor,q)
                cb.multi_controlled_x(ar(addr),anchor)
                for q in tar[1:]:cb.cx(anchor,q)
                for q in neg:cb.x(q)
            w2=list(cb.alloc_qubits(len(work)));assert set(w2)==set(work)
    load()
    cb.free(ar(work))
    for sign,k in opts['slopes']:add_unsigned(cb,x,d,k,sign)
    w2=list(cb.alloc_qubits(len(work)));assert set(w2)==set(work)
    off=phase(cb,x[:16],d,opts,cut)
    cb.free(ar(work))
    for sign,k in reversed(opts['slopes']):add_unsigned(cb,x,d,k,-sign)
    w2=list(cb.alloc_qubits(len(work)));assert set(w2)==set(work)
    load()
    for i in range(16,22):
        if ((2097152+opts['j']*65536)>>i)&1:cb.x(x[i])
    return cb.finish_circuit(),off

def test(cb,p,offs,arr,numseeds=2):
    cut,w,approx,ref,tol=arr
    idx=0;wm=0.;mrg=1;rot=None;tof=None;err=0.
    start=2097152+p['j']*65536
    qq=[km.q(i) for i in range(34)]
    for seed in range(numseeds):
        for lo in range(0,65536,1024):
            xs=range(start+lo,start+lo+1024)
            src=[sum(((x>>i)&1)<<n for n,x in enumerate(xs)) for i in range(34)]
            sim=km.Simulator(batch_size=1024,counting_operations=True,seed=9881+seed*93+lo)
            sim.use_same_registers_as(cb);sim.write_across_shots(qq,src);sim.do(cb)
            assert list(sim.read_across_shots(qq,out=int))==src
            stats=sim.operation_statistics()
            r=stats.num_z_pow(min_clifford_hierarchy_level=4)/1024;t=stats.num_toffoli_like/1024
            if rot is None:rot=r;tof=t;hmr=stats.num_hmr/1024 if hasattr(stats,'num_hmr') else None
            assert r==rot and t==tof
            for h in range(1024):
                v=float((sim.read_shot_phase(h)/2+offs)%1)
                er=abs(v-ref[lo+h]);ratio=er/tol[lo+h]
                wm=max(wm,ratio);mrg=min(mrg,tol[lo+h]-er)
                err=max(err,abs(v-approx[lo+h]))
                assert ratio<=1,(lo+h,v,ref[lo+h],ratio)
    assert err<2e-16,err
    eps=math.pi*mrg/max(1,rot)
    C=tof+rot*(.56*math.log2(1/eps)+5.3)/4
    return dict(inputs=65536,seeds=numseeds,x_start=start,x_stop_inclusive=start+65535,mean_paid=tof,
        precise_rotations=rot,worst_ratio=wm,readback_model_max_abs_error=err,
        min_absolute_margin=mrg,estimated_rotation_eps=eps,C_scope=C,scope_width_times_C=34*C)

def main():
    d=Path('artifacts');d.mkdir(exist_ok=True)
    rec=[]
    for p in json.load(open('guard_fit.json')):
        if p['p']!=1:continue
        a=expect(p);cut=a[0]
        for method in ('tree','flat'):
            c,off=build(p,cut,method);assert c.num_qubits==34
            n=f'e21_j{p["j"]}_{method}_integrated.kmb';path=d/n
            c.to_file(path,'kmb');c=km.Circuit.from_file(path,format='kmb')
            q=test(c,p,off,a)
            q.update(dict(method=method,params={k:v for k,v in p.items() if k!='table'},
                cut=cut,scope='fixed e=21, segment, correct group-global phase; x only, no delta input',
                binary=n,qubits=c.num_qubits,ops=len(c),global_turns=str(off),
                sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
            rec.append(q);print(q,flush=True)
    (d/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')

if __name__=='__main__':main()
