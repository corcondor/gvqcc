#!/usr/bin/env python3
"""Independent Native KickMix replay of emitted KMB files; not official validation."""
import hashlib, json, random
from pathlib import Path
import kickmix as km
from wb70 import A, GF, QNONLIN, mul, inv, ev, vanish, moments, pack, reference_y, project_first

def main():
    p=Path('artifacts')
    files=['wb_eval_840q.kmb','wb_eval_and_first_rank_step_887q.kmb','wb_eval_and_first_rank_step_inverse_887q.kmb']
    rec=json.loads((p/'receipt.json').read_text())
    for t in rec['tapes']: assert hashlib.sha256((p/t['name']).read_bytes()).hexdigest()==t['sha256']
    l,c,ci=[km.Circuit.from_file(str(p/f),format='kmb') for f in files]
    assert [q.num_qubits for q in (l,c,ci)]==[840,887,887]
    rng=random.Random(0xc0dec071)
    sols=[]
    for w in range(36):
        for i in range(7):
            pos=rng.sample(range(1,4096),w)
            sols.append(moments(pos,[rng.randrange(1,4096) for _ in pos]))
    V=vanish(A);Vp=[v if i%2==0 else 0 for i,v in enumerate(V[1:])]
    for p0 in (0,1,255,4095):
        y=[p0]+[0 if j%2 else rng.randrange(4096) for j in range(69)]
        sols.append(moments(A,[mul(z,inv(mul(ev(Vp,a),a))) for a,z in zip(A,y)]))
        assert reference_y(sols[-1])==y
    linear_q=[km.q(i) for i in range(840)]
    qs=[km.q(i) for i in range(QNONLIN)];stats={}
    for batch in range(4):
        rows=sols[64*batch:64*(batch+1)]
        ref=[reference_y(s) for s in rows]
        sim=km.Simulator(batch_size=64,counting_operations=True,seed=0xf001+batch)
        sim.use_same_registers_as(l)
        inp=pack(rows,840)
        sim.write_across_shots(linear_q,inp);sim.do(l)
        assert list(sim.read_across_shots(linear_q,out=int))==pack(ref,840)
        assert not sim.read_phase_flipped_across_shots().any()
        assert sim.operation_statistics().num_toffoli_like==0
        sim=km.Simulator(batch_size=64,counting_operations=True,seed=0xf001+batch)
        sim.use_same_registers_as(c)
        inp=pack(rows,QNONLIN)
        sim.write_across_shots(qs,inp);sim.do(c)
        assert list(sim.read_across_shots(qs,out=int))==pack([project_first(y) for y in ref],QNONLIN)
        assert not sim.read_phase_flipped_across_shots().any()
        assert sim.operation_statistics().num_toffoli_like==64*234090
        sim.do(ci)
        assert list(sim.read_across_shots(qs,out=int))==inp
        assert not sim.read_phase_flipped_across_shots().any()
        assert sim.operation_statistics().num_toffoli_like==64*468180
        stats[str(batch)]={'shots':64,'paid_roundtrip_mean':sim.operation_statistics().num_toffoli_like/64}
    result={'binding_version':str(km.__version__),'module_sha256':hashlib.sha256(Path(km.__file__).read_bytes()).hexdigest(),
            'native_linear_shots':256,'native_projective_first_step_forward_and_reverse_shots':256,
            'batches':stats,'value_or_ancilla_errors':0,'phase_errors':0,'official_shots':0}
    (p/'native_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
