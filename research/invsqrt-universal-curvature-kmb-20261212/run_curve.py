"""Two-chart universal curvature + sparse affine shifts, 34 wires."""
import json,math,hashlib,itertools
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import kickmix as km
import joint
from fit_curve import B,D,S,H,masked
from fit_shared import ref

def curve(o):
  code={r['j']:r for r in o['charts']}
  saved=joint.params
  def pp(p,j):
      F0,a=saved(p,j)
      a=list(a)
      if p==1 and j in code:a[0]=code[j]['A0'];a[1]=code[j]['A1']
      return F0,a
  return pp
def ar(x):return km.array(x)

def inject_offset(c,x,d,value,sign):
    sel=x[16]
    for k in range(13):
        if (abs(value)>>k)&1:
            z=d[k:]
            w=x[:len(z)-1]
            if (value>0)==(sign>0):
                c.iadd(ar([sel]+w),target=ar(z))
                if w:c.isub(ar(w),target=ar(z[1:]))
            else:
                if w:c.iadd(ar(w),target=ar(z[1:]))
                c.isub(ar([sel]+w),target=ar(z))

def inject_masks(c,adr,z,sel,w,vals):
    def toss(prefix,v):
        tar=[a for i,a in enumerate(z) if (v>>i)&1]
        if not tar:return
        cn=[sel]+adr[:len(prefix)]
        neg=[q for k,q in enumerate(adr[:len(prefix)]) if not prefix[k]]
        for q in neg:c.x(q)
        for t in tar[1:]:c.cx(tar[0],t)
        if len(cn)<=6:
            c.multi_controlled_x(ar(cn),tar[0])
        else:
            b,u=cn[-2:]
            p=cn[:-2]+[w]
            c.ccx(b,u,w);c.multi_controlled_x(ar(p),tar[0]);c.ccx(b,u,w);c.multi_controlled_x(ar(p),tar[0])
        for t in tar[1:]:c.cx(tar[0],t)
        for q in neg:c.x(q)
    def walk(prefix,prev,lst):
        g=sum((1<<i) for i in range(13) if 2*sum((v>>i)&1 for v in lst)>len(lst))
        toss(prefix,g^prev)
        if all(t==g for t in lst):return
        n=len(lst)//2
        walk(prefix+[0],g,lst[:n]);walk(prefix+[1],g,lst[n:])
    walk([],0,vals)

def build(o,group,mode):
    c=km.CircuitBuilder();c.set_max_qubits(34)
    x=list(c.alloc_qubits(22));z=list(c.alloc_qubits(12));coin=c.alloc_bits(1)[0]
    c.cx(x[16],x[17]);c.x(x[17]);c.x(x[21])
    d=[x[17]]+z;work=x[18:]
    s1,s2=[a['slopes'] for a in o['charts']]
    K=o['cut']
    bias=lambda s:-sum(z*(1<<(15-n)) for z,n in s)
    b=bias(s2);corr=bias(s1)-b
    def load():
        c.x(x[15])
        for i in range(9,15):c.cx(x[15],x[i])
        c.x(x[15])
        addr=list(reversed(x[9:15]))
        joint.lut(c,addr,d,work,[(t+b)&8191 for t in o['table']],coin,True)
        if mode=='xor':
            c.free(ar(work))
            inject_masks(c,addr,d,x[16],x[0],[(t+b)&8191 ^ (t+b+corr)&8191 for t in o['table']])
            assert set(c.alloc_qubits(4))==set(work)
        c.x(x[15])
        for i in range(9,15):c.cx(x[15],x[i])
        c.x(x[15])
    load()
    c.free(ar(work))
    if corr and mode=='add':inject_offset(c,x,d,corr,1)
    joint.arithmetic(c,x,d,0,s2,s1,1)
    assert set(c.alloc_qubits(4))==set(work)
    pars=joint.params;joint.params=curve(o)
    off=joint.phase(c,x,d,K,coin,group)
    joint.params=pars
    c.free(ar(work))
    joint.arithmetic(c,x,d,0,s2,s1,-1)
    if corr and mode=='add':inject_offset(c,x,d,corr,-1)
    assert set(c.alloc_qubits(4))==set(work)
    load()
    c.x(x[21]);c.x(x[17]);c.cx(x[16],x[17])
    return c.finish_circuit(),off

def test(c,o,off,seeds=2,sample=False):
    paid=fine=None;rec=[]
    worst_margin=1.
    for p in o['charts']:
        j=p['j'];b=2097152+j*65536
        y,tol=ref(j)
        w=np.take(o['table'],(S-1)//2)+sum(s*(D>>k) for s,k in p['slopes'])
        assert abs(w).max()<4096
        est=(p['A0']+D*p['A1']*2.**-21)*2.**-10+(D*w+masked(D,w,o['cut']))*H
        err=0.;rat=0.;ming=1.
        offs=range(0,65536,1024) if not sample else (0,16384,32768,64512)
        for seed in range(seeds):
            for off0 in offs:
                xs=range(b+off0,b+off0+1024)
                iq=[km.q(t) for t in range(c.num_qubits)]
                raw=[sum(((v>>j)&1)<<k for k,v in enumerate(xs)) for j in range(c.num_qubits)]
                sim=km.Simulator(batch_size=1024,counting_operations=True,seed=0x91d+seed*13+off0)
                sim.use_same_registers_as(c);sim.write_across_shots(iq,raw);sim.do(c)
                assert list(sim.read_across_shots(iq,out=int))==raw
                st=sim.operation_statistics()
                now=st.num_toffoli_like/1024;rots=st.num_z_pow(min_clifford_hierarchy_level=4)/1024
                if paid is None:paid,fine=now,rots
                assert (paid,fine)==(now,rots)
                for k in range(1024):
                    got=float((sim.read_shot_phase(k)/2+off)%1)
                    err=max(err,abs(got-est[k+off0]));dr=abs(got-y[k+off0])
                    rat=max(rat,dr/tol[k+off0]);ming=min(ming,tol[k+off0]-dr)
        assert err<5e-16 and rat<1,(p,err,rat)
        worst_margin=min(worst_margin,float(np.min(tol-abs(est-y))))
        rec.append(dict(chart=j,start=b,stop=b+65535,exact_model_max_deviation=err,worst_ratio=rat,
                        margin=ming,unique=65536 if not sample else len(offs)*1024,seeds=seeds))
    e=math.pi*worst_margin/fine
    C=paid+fine*(.56*math.log2(1/e)+5.3)/4
    return dict(Q=o['Q'],cutoff=o['cut'],shifts=[a['slopes'] for a in o['charts']],
                paid=paid,fine_rotations=fine,mean_cost_estimate=C,width_times_C=c.num_qubits*C,charts=rec,
                wrong_phase_or_restoration=0,common_phase_offset=str(off),qubits=c.num_qubits)

def main():
    p=Path('artifacts');p.mkdir(exist_ok=True)
    cases=json.loads(Path('curve_fit.json').read_text())
    trials=[]
    for j,o in enumerate(cases):
        if any(k>15 for row in o["charts"] for s,k in row["slopes"]):continue
        for mode,g in itertools.product(('xor','add'),(False,True)):
            c,off=build(o,g,mode)
            r=test(c,o,off,seeds=1,sample=True)
            trials.append((r['width_times_C'],j,g,mode))
            print('trial',j,g,mode,r['paid'],r['fine_rotations'],float(r['width_times_C']),flush=True)
    # Keep strongest actual circuit of the two phase synthesis routes.
    final=[]
    for g in (False,True):
        _,j,_,mode=min(v for v in trials if v[2]==g)
        o=cases[j]
        c,off=build(o,g,mode);assert c.num_qubits==34
        q=p/('curvature_'+('triple' if g else 'parity')+'.kmb')
        c.to_file(q,'kmb');c=km.Circuit.from_file(q,format='kmb')
        v=test(c,o,off)
        v.update(case=j,grouped=g,offset_mode=mode,name=q.name,ops=len(c),bytes=q.stat().st_size,sha256=hashlib.sha256(q.read_bytes()).hexdigest())
        final.append(v);print('final',v,flush=True)
    (p/'receipt.json').write_text(json.dumps(final,indent=2)+'\n')
    (p/'trial_index.json').write_text(json.dumps(trials,indent=2)+'\n')
if __name__=='__main__':main()
