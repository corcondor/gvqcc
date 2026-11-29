"""Independent oracle plus native KickMix check of the reconstructed quotient PIT."""
import argparse,hashlib,json,random,time,struct
from pathlib import Path
import numpy as np
import kickmix as km
from projected_residual import make,profile
from donor_mixed import fixtures,ev,m24
from primitives import mul

ROOT=Path(__file__).resolve().parent;OUT=ROOT/'artifacts/projected_residual'


def keep(shown):
    return shown['T']+sum((sum(a,[]) for a in shown['evaluations']),[])+sum(shown['scales'],[])+shown['root_coins']


def expected(res,b,shown,lane):
    def val(bits):return sum(((b[i]>>lane)&1)<<j for j,i in enumerate(bits))
    v=0
    for i,(width,Q,terms,offset) in enumerate(profile()):
        sample=shown['evaluations'][i]
        a=(val(sample[1])|(val(sample[0])<<12)) if width==24 else val(sample[0])
        scale=val(shown['scales'][i]);assert scale
        f=m24 if width==24 else mul
        v^=Q(f(scale,ev(res,a,f)))<<offset
    T=val(shown['T']);result=v&((1<<57)-1);tail=v>>57
    for k in range(57):
        bit=0
        for j in range(6):bit^=(tail>>j&1)&(T>>(k+5-j)&1)
        result^=bit<<k
    return not result


def replay(c,shown,rows,res,seed):
    n=len(rows);mask=(1<<n)-1;q=[0]*900;b=[0]*c.B;st=[mask];ph=0;paid=0;rng=random.Random(seed)
    for lane,row in enumerate(rows):
        for j,x in enumerate(row):
            for k in range(12):q[12*j+k]|=((x>>k&1)<<lane)
    initial=q[:]
    for op,a,d,z,m,k in c.g:
        if op==129:st.append(st[-1]&b[k]);continue
        if op==1:st.pop();continue
        act=st[-1]&(b[k] if op&128 else mask);t=op&127
        if t in (48,49):paid+=act.bit_count()
        if t==64:b[m]&=~act
        elif t==65:b[m]|=act
        elif t==66:b[m]^=act
        elif t==17:q[a]^=act
        elif t==33:q[d]^=q[a]&act
        elif t==32:ph^=q[a]&q[d]&act
        elif t==48:ph^=q[a]&q[d]&q[z]&act
        elif t==49:q[z]^=q[a]&q[d]&act
        elif t==80:
            coin=rng.getrandbits(n);ph^=q[a]&coin&act;q[a]&=~act;b[m]=(b[m]&~act)|(coin&act)
        else:raise ValueError(t)
    assert q==initial and len(st)==1
    assert ph==sum(int(expected(r,b,shown,i))<<i for i,r in enumerate(res))
    live=set(keep(shown));assert all(not x for i,x in enumerate(b) if i not in live)
    a,bm=(b[j].bit_count() for j in shown['root_coins'])
    assert paid==589*n+13*a+14*bm
    return dict(seed=seed,shots=n,errors=0,paid_total=paid,root_one_counts=[a,bm])


def native(c,path,initial,seed,shown,res,probe=None):
    circ=km.Circuit.from_file(str(path));sim=km.Simulator(batch_size=initial.shape[1],seed=seed,counting_operations=True)
    sim.use_same_registers_as(circ);qs=km.array([km.q(i) for i in range(900)])
    sim.write_across_shots(qs,initial);sim.do(circ)
    wantq=initial.copy();assert np.array_equal(sim.read_across_shots(qs),wantq)
    b=sim.read_across_shots(km.array([km.b(i) for i in range(c.B)]));packed=[0]*c.B
    live=set(keep(shown))
    if probe is not None:live.add(probe)
    for j in live:packed[j]=sum(int(x)<<i for i,x in enumerate(b[j]))
    assert not b[[i for i in range(c.B) if i not in live]].any()
    want=np.array([expected(r,packed,shown,i) for i,r in enumerate(res)],bool)
    if probe is not None:want^=b[probe]
    actual=sim.read_phase_flipped_across_shots();assert np.array_equal(actual,want)
    counts=[int(b[j].sum()) for j in shown['root_coins']];n=initial.shape[1]
    paid=int(sim.operation_statistics().num_toffoli_like);assert paid==589*n+13*counts[0]+14*counts[1]
    return dict(seed=seed,shots=n,value_errors=0,phase_errors=0,private_errors=0,paid_total=paid,
        paid_mean=paid/n,root_one_counts=counts,collisions=sum(bool(actual[i]) and any(r) for i,r in enumerate(res))),actual,b


def main():
    p=argparse.ArgumentParser();p.add_argument('--shots',type=int,default=512)
    p.add_argument('--out',type=Path,default=ROOT/'projected_residual_receipt.json');a=p.parse_args()
    start=time.time();OUT.mkdir(parents=True,exist_ok=True)
    rows,res=fixtures(a.shots);initial=np.zeros((900,a.shots),bool)
    for i,row in enumerate(rows):
        for j,x in enumerate(row):
            for k in range(12):initial[12*j+k,i]=bool(x>>k&1)
    c,shown,info=make(True);path=OUT/'projected.diag.kmb';info['sha256']=c.write(path)
    tests=[];replays=[];phases={}
    for seed in (17,391,20261129):
        replays.append(replay(c,shown,rows,res,seed));r,phase,b=native(c,path,initial,seed,shown,res)
        tests.append(r);phases[seed]=phase.copy()
    probe=c.alloc(1)[0];c.qx(899);c.hmr(899,probe);probe_path=OUT/'projected.probe.kmb';c.write(probe_path)
    for seed in (17,391,20261129):native(c,probe_path,initial,seed,shown,res,probe)
    clean,unused,ci=make(False);clean_path=OUT/'projected.clean.kmb';ci['sha256']=clean.write(clean_path)
    for seed in (17,391,20261129):
        circ=km.Circuit.from_file(str(clean_path));s=km.Simulator(batch_size=a.shots,seed=seed,counting_operations=True)
        s.use_same_registers_as(circ);qs=km.array([km.q(i) for i in range(900)]);s.write_across_shots(qs,initial);s.do(circ)
        assert np.array_equal(s.read_across_shots(qs),initial)
        assert not s.read_across_shots(km.array([km.b(i) for i in range(clean.B)])).any()
        assert np.array_equal(s.read_phase_flipped_across_shots(),phases[seed])
    receipt=dict(scope='Independently reconstructed peer quotient residual detector; not a full splice',
        diagnostic=info,production=ci,shots=a.shots,replays=replays,native=tests,
        fixture_seed=20261129,fixture_sha256=hashlib.sha256(b''.join(struct.pack('<H',x) for row in rows for x in row)).hexdigest(),
        tensor_basis_checks=1440,private_and_quantum_restoration_errors=0,probe_checks=3*a.shots,
        full_decoder_verified=False,official_score_claimed=False,seconds=time.time()-start)
    a.out.write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2),flush=True)


if __name__=='__main__':main()
