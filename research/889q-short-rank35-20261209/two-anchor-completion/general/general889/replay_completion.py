"""Use 2abc4bb8's recorded input/measurement seeds to check the new CPU solver and KMB stages."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import kickmix as km
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / 'full889'), str(HERE.parent / 'completion')]
from measure import BASE_SHA, TABLES, digest_array, ordinary, read_lines, seed_pairs
from replay import field_product, read_circuit, verify_replay

PIN = '2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e'
ANCHORS = (127,3125)
LANES = 256
SAMPLE_DTYPE = np.dtype([('s','<u2',70),('m','<u2',4095),('p','u1')])


def verify_native(circuit, official, inputs, expected, seed):
    result = {'value_mismatches':0,'ancilla_mismatches':0,'phase_mismatches':0,'executed_paid':0}
    verify_replay(official,circuit,result,inputs,expected,seed)
    if any(result[k] for k in ('value_mismatches','ancilla_mismatches','phase_mismatches')):
        raise AssertionError(result)
    return result['executed_paid']


def mul(a,b):
    return field_product(TABLES,a,b).astype('<u2')


def invoke_chart(args, label, raw):
    cases = args.scratch/(label+'-cases.bin')
    command = [str(args.chart),str(raw),str(cases),*map(str,ANCHORS)]
    info = json.loads(subprocess.run(command,check=True,capture_output=True,text=True).stdout)
    return info, np.fromfile(cases,dtype='<u2').reshape(-1,112)


def check_lift(args, cases, seeds):
    from measure import official
    forward,meta = read_circuit(args.kmb,'rank34-lift',889)
    backward,meta_back = read_circuit(args.kmb,'rank34-lift-roundtrip',889)
    a,b = TABLES.antilog[list(ANCHORS)]
    r,s = TABLES.antilog[-TABLES.log[[a,b]]%4095]
    pays = [0,0]
    shot = cases[:,110].astype(np.int64) + (cases[:,111].astype(np.int64) << 16)
    used = 0
    boundaries = np.searchsorted(shot,LANES*np.arange(len(seeds)+1))
    for batch_id,(lo,hi) in enumerate(zip(boundaries[:-1],boundaries[1:],strict=True)):
        if lo == hi:
            continue
        lanes = shot[lo:hi] % LANES
        values = cases[lo:hi]
        batch = np.zeros((LANES,cases.shape[1]),dtype='<u2')
        batch[lanes] = values
        used += 1
        entries = batch[:,:72]
        input_measurement = seeds[batch_id]
        u,v,w,t = entries[:,68:72].T
        inv_u = TABLES.antilog[-TABLES.log[np.where(u!=0,u,1)]%4095]
        inv_v = TABLES.antilog[-TABLES.log[np.where(v!=0,v,1)]%4095]
        q0 = np.column_stack((np.ones(LANES,dtype='<u2'),entries[:,:34],np.zeros(LANES,dtype='<u2')))
        x = mul(inv_u,w)
        y = mul(inv_v,t)
        beta = mul(x^y,TABLES.antilog[-TABLES.log[r^s]%4095])
        alpha = x ^ mul(r,beta)
        lifted = np.column_stack((np.zeros((LANES,2),dtype='<u2'),entries[:,34:68]))
        shifted = np.column_stack((np.zeros(LANES,dtype='<u2'),q0[:,:35]))
        lifted ^= mul(alpha[:,None],q0)
        lifted ^= mul(beta[:,None],shifted)
        expected = entries.copy()
        expected[:,34:68],expected[:,70:72] = lifted[:,2:],lifted[:,:2]
        pays[0] += verify_native(forward,official,entries,expected,input_measurement)
        pays[1] += verify_native(backward,official,entries,entries,input_measurement)
        both = (u!=0)&(v!=0)
        if not (alpha[both]!=0).all():
            raise AssertionError('zero scale on the regular chart')
        lifted[both] = mul(lifted[both],TABLES.antilog[-TABLES.log[alpha[both]]%4095,None])
        # Degenerate boundary cases preserve Q0. The phase consumer would use
        # the two boundary flags to select it or multiply by a public linear factor.
        lifted[~both] = q0[~both]
        left = (u!=0)&(v==0)
        right = (v!=0)&(u==0)
        lifted[left] ^= mul(a,shifted[left])
        lifted[right] ^= mul(b,shifted[right])
        if not np.array_equal(lifted[lanes],values[:,72:108]):
            raise AssertionError('selected construction differs from raw BM')
    shots = used*LANES
    out = dict(samples=len(cases),native_lanes=shots,locator_disagreements=0,
               value_mismatches=0,phase_mismatches=0,ancilla_mismatches=0,
               forward={**meta,'mean_paid':pays[0]/shots},roundtrip={**meta_back,'mean_paid':pays[1]/shots})
    return out


def verify_initialization(args,sy,seed):
    from measure import official
    cir, meta = read_circuit(args.kmb,'anchor-seed',864)
    a,b = TABLES.antilog[list(ANCHORS)]
    r,s = TABLES.antilog[-TABLES.log[[a,b]]%4095]
    expected = np.zeros((LANES,72),dtype='<u2')
    d = sy[:,1] ^ field_product(TABLES,a^b,sy[:,0])
    expected[:,0] = sy[:,0] ^ field_product(TABLES,r,d)
    expected[:,1] = sy[:,0] ^ field_product(TABLES,s,d)
    expected[:,2:70] = sy[:,2:] ^ field_product(TABLES,a^b,sy[:,1:-1]) ^ field_product(TABLES,field_product(TABLES,a,b),sy[:,:-2])
    expected[:,70] = field_product(TABLES,r,r)
    expected[:,71] = field_product(TABLES,s,s)
    paid = verify_native(cir,official,sy,expected,seed)
    return dict(meta,shots=LANES,mean_paid=paid/LANES,value_mismatches=0,phase_mismatches=0,ancilla_mismatches=0)


def panel(args, name, salt, pin):
    rows = read_lines(args.scored/(name+'.jsonl'))
    input_hash = hashlib.sha256()
    measure_seeds = []
    raw_file = args.scratch/(name+'-raw.bin')
    boundary_file = args.scratch/(name+'-boundary.bin')
    with (args.scratch/(name+'-cpu.stderr')).open('wb') as err, raw_file.open('wb') as raw:
        phase_mode = '--with-factored-phase' if args.factored_phase else (
            '--with-projected-phase' if args.projected_phase else '--with-phase')
        command = [str(args.cpu),'-',str(boundary_file),*map(str,ANCHORS),phase_mode]
        with subprocess.Popen(command,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=err) as cpu:
            for row, (start,sample,seed) in zip(rows,seed_pairs(pin,salt,len(rows)),strict=True):
                if (row['start'],int(row['sample_seed']),int(row['measurement_seed'])) != (start,sample,seed):
                    raise ValueError('seed mismatch against the recorded 2abc4bb8 run')
                measure_seeds.append(seed)
                sy,masks,signs = ordinary(sample)
                sample_sha = digest_array(sy.astype('<u2'),masks.astype('<u2'),signs)
                if 'input_sha256' in row and sample_sha != row['input_sha256']:
                    raise ValueError('input mismatch against recorded Native comparison')
                input_hash.update(bytes.fromhex(sample_sha))
                raw.write(sy.astype('<u2').tobytes())
                rec = np.empty(LANES,dtype=SAMPLE_DTYPE)
                rec['s'],rec['m'],rec['p'] = sy,masks,signs
                cpu.stdin.write(rec.tobytes())
                if start == 0:
                    initial = verify_initialization(args,sy,seed)
                batch = start//LANES+1
                if batch % 25 == 0 or batch == len(rows):
                    print(name,'CPU',batch,'/',len(rows),flush=True)
            cpu.stdin.close()
            stats = json.loads(cpu.stdout.read())
            if cpu.wait(): raise subprocess.CalledProcessError(cpu.returncode,command)
    (args.scratch/(name+'-cpu.json')).write_text(json.dumps(stats,indent=2)+'\n',encoding='utf-8')
    chart, data = invoke_chart(args,name,raw_file)
    measured = check_lift(args,data,measure_seeds)
    return dict(salt=salt,seed_tape=pin,baseline=PIN,panel=name,cpu=stats,chart=chart,lift_native=measured,
                projection_native=initial,source_input_digest=input_hash.hexdigest())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ('cpu','chart','kmb','scratch','scored','out'):
        p.add_argument('--'+flag,type=Path,required=True)
    p.add_argument('--panels',nargs='+',default=['paired','default','notebook'])
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--projected-phase',action='store_true')
    mode.add_argument('--factored-phase',action='store_true')
    args = p.parse_args()
    args.cpu,args.chart = args.cpu.resolve(),args.chart.resolve()
    args.scratch.mkdir(parents=True,exist_ok=True)
    configs = {'paired':('',BASE_SHA),'default':('',PIN),'notebook':('notebook-verification',PIN)}
    def run(tag):
        value = panel(args,tag,*configs[tag])
        (args.scratch/(tag+'-results.json')).write_text(json.dumps(value,indent=2)+'\n',encoding='utf-8')
        return value
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(run,args.panels))
    args.out.write_text(json.dumps(results,indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':
    main()
