"""Compare the physical finite chart with independent homogeneous matrix arithmetic."""
import json
import hashlib
from pathlib import Path
import numpy as np
import kickmix as km
import projective as p

def action(a,b,c,d,z):
    if z is None:return None if c==0 else p.FIELD.mul(a,p.FIELD.invert(c))
    den=p.FIELD.mul(c,z)^d
    return None if not den else p.FIELD.mul(p.FIELD.mul(a,z)^b,p.FIELD.invert(den))
def truth(heads,axis,w,mode):
    x=p.POINTS[axis]
    # Each forward fragment is z -> (1/z + h)/q, followed by an inverse.
    a,b,c,d=1,0,0,1
    middle=[]
    for i,(h0,h1) in enumerate(heads):
        h=int(h0)^p.FIELD.mul(int(h1),x)
        q=p.FACTORS[axis][i]
        if a:middle.append(p.FIELD.mul(b,p.FIELD.invert(a))) # a*z+b = 0
        a,b,c,d=c^p.FIELD.mul(h,a),d^p.FIELD.mul(h,b),p.FIELD.mul(q,a),p.FIELD.mul(q,b)
    a,b,c,d=c,d,a,b
    if mode==0 and c:w=p.FIELD.mul(d,p.FIELD.invert(c))
    elif mode==1 and a:w=p.FIELD.mul(b,p.FIELD.invert(a))
    elif mode==2 and middle:w=middle[len(middle)//2]
    got=action(a,b,c,d,w)
    if got is None:got=action(a,b,c,d,None)
    assert got is not None
    return w,got
def test(out):
    b=km.CircuitBuilder();b.set_max_qubits(889);q=b.alloc_qubits(865);mask=b.alloc_bits(24)
    heads=[q[i:i+24] for i in range(0,792,24)]
    words=[q[816:828],q[828:840]]
    for i,w in enumerate(words):p.complete(b,heads,w,i,False)
    forward=b.finish_circuit()
    for i,w in enumerate(words):b.cz(mask[i*12:i*12+12],w)
    for i in (1,0):p.complete(b,heads,words[i],i,True)
    full=b.finish_circuit()
    rng=np.random.default_rng(202612090813)
    h=rng.integers(0,4096,(256,33,2))
    m=rng.integers(0,4096,(256,2));inp=rng.integers(0,4096,(256,2));val=inp.copy()
    for lane in range(256):
        for i in (0,1):
            inp[lane,i],val[lane,i]=truth(h[lane],i,int(inp[lane,i]),lane%4)
    bits=lambda w: ((w[:,:,None]>>np.arange(12))&1).reshape(len(w),-1).T.astype(bool)
    source=np.zeros((865,256),dtype=bool);source[:792]=bits(h.reshape(256,-1));source[816:840]=bits(inp)
    true_phase=np.array([sum(int(z).bit_count() for z in mm&tt)%2 for mm,tt in zip(m,val)])
    rows={}
    for coin in (20261209042,20261209043):
        row={}
        for name,c,phase in [('forward',forward,np.zeros(256)),('marked-echo',full,true_phase)]:
            sim=km.Simulator(batch_size=256,seed=coin,counting_operations=True)
            sim.write_across_shots(q,source);sim.write_across_shots(mask,bits(m));sim.do(c)
            target=source.copy()
            if name=='forward':target[816:840]=bits(val)
            qbad=(sim.read_across_shots(q)!=target).any(axis=0)
            work=sim.read_across_shots(km.array([km.q(i) for i in range(865,c.num_qubits)])).any(axis=0)
            ph=sim.read_phase_flipped_across_shots()!=phase
            row[name]={'data':np.flatnonzero(qbad).tolist(),'work':np.flatnonzero(work).tolist(),
                       'phase':np.flatnonzero(ph).tolist(),'paid':sim.operation_statistics().num_toffoli_like/256}
        rows[str(coin)]=row
    dest=out/'projective-local-native.json'
    dest.write_text(json.dumps({'shots_per_seed':256,'groups':['final-pole','final-zero','interior-zero','random'],'rows':rows},indent=2)+'\n')
    print(rows,flush=True)
    assert all(not vals[k] for row in rows.values() for vals in row.values() for k in ('data','work','phase'))
if __name__=='__main__':test(Path(__file__).resolve().parent)
