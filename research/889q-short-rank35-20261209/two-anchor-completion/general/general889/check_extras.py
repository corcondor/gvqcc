"""Native checks of the public-mask transport and the alternate degree-35 chart."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import kickmix as km
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/'full889'),str(HERE.parent/'completion')]
from measure import bits_low_memory, ordinary, read_lines, sha
from replay_completion import ANCHORS, mul, verify_native
from transport_mask import DUAL, EXP, TRACE, field, inverse


def verify_mask(circuit, sy, masks, expected, phase, seed):
    sim = km.Simulator(batch_size=256,seed=seed,counting_operations=True)
    q = km.array([km.q(w) for w in range(circuit.num_qubits)])
    m = km.array([km.b(w) for w in range(49140)])
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(q[:840],bits_low_memory(sy,12))
    sim.write_across_shots(m,bits_low_memory(masks,12))
    sim.do(circuit)
    checks = (
        np.array_equal(sim.read_across_shots(q[:840]),bits_low_memory(sy,12)),
        np.array_equal(sim.read_across_shots(m),bits_low_memory(expected,12)),
        np.array_equal(sim.read_phase_flipped_across_shots(),phase),
        sim.operation_statistics().num_toffoli_like == 0,
    )
    if not all(checks): raise AssertionError(f'mask check failed {checks}')
    internal = km.array([km.b(w) for w in range(49140,49164)])
    return sim.read_across_shots(internal)


def mask_tests(kmb,scored):
    a,b = (EXP[i] for i in ANCHORS)
    elements = np.asarray(EXP,dtype=np.uint16)
    forward, back = [km.Circuit.from_file(kmb/name,format='kmb') for name in ('mask-project.kmb','mask-roundtrip-phase.kmb')]
    trace, dual = np.asarray(TRACE,dtype=np.uint16), np.asarray(DUAL,dtype=np.uint16)
    inverse_scale = np.array([0 if v in (a,b) else inverse(field(v^a,v^b)) for v in EXP],dtype=np.uint16)
    results = {}
    for panel in ('paired','default','notebook'):
        rows = read_lines(scored/(panel+'.jsonl'))[:4]
        for row in rows:
            sy,masks,_ = ordinary(int(row['sample_seed']))
            seed = int(row['measurement_seed'])
            ma,mb = masks[:,list(ANCHORS)].T
            f = mul(dual[ma],inverse(a))
            g = mul(dual[mb],inverse(b))
            c2 = mul(f^g,inverse(a^b))
            c1 = f^mul(a,c2)
            extra = (trace[c1]&sy[:,0]) ^ (trace[c2]&sy[:,1])
            phase = np.array([int(v).bit_count()%2 for v in extra],dtype=bool)
            correction = mul(elements,c1[:,None]^mul(elements,c2[:,None]))
            projected = trace[mul(dual[masks]^correction,inverse_scale)]
            tmp = verify_mask(forward,sy,masks,projected,phase,seed)
            if not np.array_equal(tmp,bits_low_memory(np.column_stack((ma,mb)),12)):
                raise AssertionError('anchor masks were not saved')
            if verify_mask(back,sy,masks,masks,phase,seed).any():
                raise AssertionError('anchor scratch was not cleared')
        results[panel] = {'shots':len(rows)*256,'paid':0,'failed':0}
    return results


def dual_tests(kmb, scored, raw, chart):
    forward,back = [km.Circuit.from_file(kmb/name,format='kmb') for name in ('dual-lift.kmb','dual-lift-roundtrip.kmb')]
    a,b = [EXP[i] for i in ANCHORS]
    r,s = inverse(a),inverse(b)
    records = raw.parent/'dual-cases.bin'
    both_anchors = raw.parent/'both-anchor-cases.bin'
    command = [str(chart.resolve()),str(raw),str(raw.parent/'chart-recheck.bin'),*map(str,ANCHORS),
               str(records),str(both_anchors)]
    chart_meta = json.loads(subprocess.run(command,capture_output=True,text=True,check=True).stdout)
    data = np.fromfile(records,dtype='<u2').reshape(-1,110)
    by_batch = {}
    for row in data:
        batch,lane = divmod(int(row[108])+(int(row[109])<<16),256)
        by_batch.setdefault(batch,[]).append((lane,row))
    source = read_lines(scored/'default.jsonl')
    for batch,rows in by_batch.items():
        lanes = [i for i,_ in rows]
        table = np.zeros((256,110),dtype='<u2')
        table[:,68:70] = 1
        table[lanes] = [v for _,v in rows]
        initial = np.zeros((889,256),dtype=bool)
        initial[:864] = bits_low_memory(table[:,:72],12)
        initial[888] = table[:,72]
        u,v,w,t = table[:,68:72].T
        x = mul(w,np.array([inverse(int(i)) for i in u],dtype=np.uint16))
        y = mul(t,np.array([inverse(int(i)) for i in v],dtype=np.uint16))
        beta = mul(x^y,inverse(r^s))
        alpha = x^mul(beta,r)
        expected = table[:,:72].copy()
        expected[:,70],expected[:,71] = alpha,beta
        small = np.column_stack((table[:,72],table[:,:33],np.zeros(256,dtype=np.uint16)))
        zsmall = np.column_stack((np.zeros(256,dtype=np.uint16),small[:,:34]))
        expected[:,33:68] ^= mul(alpha[:,None],small) ^ mul(beta[:,None],zsmall)
        if not np.array_equal(expected[lanes,33:68],table[lanes,73:108]):
            raise AssertionError('dual chart locator mismatch')
        seen = initial.copy()
        seen[:864] = bits_low_memory(expected,12)
        for circuit,wanted in ((forward,seen),(back,initial)):
            sim = km.Simulator(batch_size=256,seed=int(source[batch]['measurement_seed']),counting_operations=True)
            q = km.array([km.q(i) for i in range(889)])
            sim.use_same_registers_as(circuit)
            sim.write_across_shots(q,initial)
            sim.do(circuit)
            if not np.array_equal(sim.read_across_shots(q),wanted) or sim.read_phase_flipped_across_shots().any():
                raise AssertionError('dual Native mismatch')
            if sim.operation_statistics().num_toffoli_like != 256*circuit.operation_statistics().num_toffoli_like:
                raise AssertionError('dual paid mismatch')
    known = np.fromfile(both_anchors,dtype='<u2').reshape(-1,70)
    if len(known):
        from measure import official
        append = km.Circuit.from_file(kmb/'two-anchor-lift.kmb',format='kmb')
        for row in known:
            batch,lane = divmod(int(row[68])+(int(row[69])<<16),256)
            initial = np.zeros((256,35),dtype='<u2')
            expected = initial.copy()
            initial[lane,:33] = row[:33]
            expected[lane] = row[33:68]
            # The implicit monic coefficient is also present in all padded lanes.
            expected[:,0] = a^b
            expected[:,1] = field(a,b)
            expected[lane] = row[33:68]
            if verify_native(append,official,initial,expected,int(source[batch]['measurement_seed'])):
                raise AssertionError('unexpected two-anchor paid')
    return dict(chart=chart_meta,native_records=len(data),lag_one=int(data[:,72].sum()),failed=0,
                rank33_both_anchors=len(known),
                paid=forward.operation_statistics().num_toffoli_like,
                roundtrip_paid=back.operation_statistics().num_toffoli_like)


def force_both_shapes(raw,records):
    rng = np.random.default_rng(343535)
    allowed = np.setdiff1d(np.arange(4095),ANCHORS)
    a,b = [EXP[i] for i in ANCHORS]
    from measure import TABLES
    with raw.open('wb') as plain, records.open('wb') as phases:
        for k in range(256):
            # The first shape has T0..T33=0. The second has the same first
            # 67 moments as a disjoint weight-33 word, then diverges.
            positions = rng.choice(allowed,35 if k%2 else 68,replace=False)
            x = [EXP[i] for i in positions]
            amp = []
            for i in range(35):
                den = field(x[i],field(x[i]^a,x[i]^b))
                for j in range(len(x)):
                    if i != j: den = field(den,x[i]^x[j])
                amp.append(inverse(den))
            powers = np.arange(1,71)[:,None]*positions[None,:35]
            sy = np.bitwise_xor.reduce(TABLES.antilog[(TABLES.log[amp][None,:]+powers)%4095],axis=1)
            mask = rng.integers(0,4096,4095,dtype='<u2')
            phase = sum((int(mask[p])&v).bit_count() for p,v in zip(positions[:35],amp,strict=True))&1
            blob = sy.astype('<u2').tobytes()
            plain.write(blob)
            phases.write(blob+mask.tobytes()+bytes([phase]))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for field_name in ('kmb','scored','raw','chart','out'):
        p.add_argument('--'+field_name,type=Path,required=True)
    p.add_argument('--cpu',type=Path)
    args = p.parse_args()
    result = {'transport':mask_tests(args.kmb,args.scored),
              'dual_chart':dual_tests(args.kmb,args.scored,args.raw,args.chart),
              'sha256':{p.name:sha(p) for p in args.kmb.glob('*.kmb')}}
    if args.cpu:
        raw,records = [args.out.parent/('forced-dual-'+kind+'.bin') for kind in ('raw','phase')]
        force_both_shapes(raw,records)
        result['forced_dual'] = dual_tests(args.kmb,args.scored,raw,args.chart)
        if result['forced_dual']['native_records'] != 256:
            raise AssertionError('forced coefficient shapes did not reach the dual chart')
        command = [str(args.cpu.resolve()),str(records),str(args.out.parent/'forced-dual-results.bin'),
                   *map(str,ANCHORS),'--with-projected-phase']
        result['forced_dual_cpu'] = json.loads(subprocess.run(command,capture_output=True,text=True,check=True).stdout)
    args.out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
