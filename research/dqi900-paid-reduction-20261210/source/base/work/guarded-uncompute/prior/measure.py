"""Full-tape paired KickMix regression and stock-verifier two-salt replay."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
import gc
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import time

import kickmix as km
import numpy as np

import verify_submission_dqi as official
from full_tape import BASE_SHA, BASE_MEMBER
from kmb_zip_stream import load_zip, canonical_sha256
from score_native256 import Runtime, TapeShape


LANES = 256
SALTS = ('', 'notebook-verification')
VERIFIER_SHA = 'f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65'
ENGINE_SHA = '6f240849dd5ab0797f773b487ec1d989886165b021f37c9e4378c5c042245926'
HERE = Path(__file__).resolve().parent
SPEC = official.ProblemSpecDQI.benchmark_instance()
TABLES = official.FieldTables(km.GF2Field(12))
WEIGHTS = official.optimal_dqi_weights(SPEC.m,SPEC.max_errors,SPEC.degree,SPEC.r)**2


def json_write(path, payload):
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(payload,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    temp.replace(path)


def digest_array(*arrays):
    h = hashlib.sha256()
    for array in arrays:
        h.update(np.ascontiguousarray(array))
    return h.hexdigest()


def sha(path):
    with path.open('rb') as reader:
        return hashlib.file_digest(reader,'sha256').hexdigest()


def bits_low_memory(values, degree):
    bytes_le = np.asarray(values,dtype='<u2',order='C').view(np.uint8).reshape(*values.shape,2)
    return np.unpackbits(bytes_le,axis=2,bitorder='little')[:,:,:degree].transpose(1,2,0).reshape(-1,len(values)).view(np.bool_)


def seed_pairs(pin, salt, batches=400):
    root = official._initial_seed(pin,salt)
    pairs = np.random.SeedSequence(root,pool_size=8).generate_state(3200,dtype=np.uint64).reshape(400,2,4)
    return [(i*LANES,int.from_bytes(pair[0],'little'),int.from_bytes(pair[1],'little')) for i,pair in enumerate(pairs[:batches])]


def ordinary(sample):
    return official.sample_shots(SPEC,TABLES,np.random.default_rng(sample),LANES,WEIGHTS)


def forced(batch):
    rng = np.random.default_rng(343550+batch)
    syndrome = np.zeros((LANES,70),dtype='<u2')
    masks = rng.integers(0,4096,size=(LANES,4095),dtype='<u2')
    signs = np.zeros(LANES,dtype=np.bool_)
    groups = np.zeros(LANES,dtype=np.uint8)
    exps = np.arange(1,71)[:,None]
    for lane in range(LANES):
        label = lane // 32
        n_inside, n_outside = ((34,1),(34,1),(33,1),(16,1),(0,1),(34,0),(33,2),(0,0))[label]
        inside = rng.choice(34,size=n_inside,replace=False)
        outside = rng.choice(4025,size=n_outside,replace=False)+70
        positions = np.r_[inside,outside]
        mag = rng.integers(1,4096,size=len(positions),dtype=np.uint16)
        syndrome[lane] = np.bitwise_xor.reduce(TABLES.antilog[(TABLES.log[mag] + exps*positions)%4095],axis=1)
        signs[lane] = sum(int(v).bit_count() for v in mag & masks[lane,positions]) & 1
        groups[lane] = label
    return syndrome,masks,signs,groups


def packed_hex(values):
    return np.packbits(values,bitorder='little').tobytes().hex()


def unpack_hex(bits):
    return np.unpackbits(np.frombuffer(bytes.fromhex(bits),dtype=np.uint8),bitorder='little').view(np.bool_)


def match_interface(circuit):
    s,m,a = official.validate_registers(circuit,SPEC)
    if [r.id for r in s] != list(range(840)) or [r.id for r in m] != list(range(49140)):
        raise ValueError('unexpected physical register order')
    return km.array(s),km.array(m),a


def raw_batch(runtime, circuit, wires, sy, masks, expected, seed, stock=False, capture_state=False):
    s,m,a = wires
    input_s = bits_low_memory(sy,12)
    input_m = bits_low_memory(masks,12)
    sim = runtime.Simulator(batch_size=LANES,debug_print=False,counting_operations=True,seed=seed)
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(s,input_s)
    sim.write_across_shots(m,input_m)
    sim.do(circuit)
    changed = (sim.read_across_shots(s) != input_s).any(axis=0)
    ancilla = sim.read_across_shots(a).any(axis=0)
    if stock:
        public = (sim.read_across_shots(m) != input_m).any(axis=0)
    else:
        public = np.unpackbits(np.bitwise_or.reduce(sim.b ^ sim.inputs[km.b][1],axis=0),bitorder='little').view(np.bool_)
    phase = sim.read_phase_flipped_across_shots()
    statistics = dict(sim.operation_statistics())
    raw_paid = sum(statistics.get(name,0) for name in ('CCX','CCZ','CSWAP'))
    fail = (phase != expected) & ~(changed | ancilla)
    result = dict(syndrome=int(changed.sum()), ancilla=int(ancilla.sum()), mask=int(public.sum()),
                  phase=int(fail.sum()), raw_phase_bits=packed_hex(phase),
                  value_bits=packed_hex(changed | ancilla), error_bits=packed_hex(changed | ancilla | fail),
                  value=int((changed | ancilla).sum()),paid=int(raw_paid), counts=dict(statistics),
                  input_sha256=digest_array(sy.astype('<u2'),masks.astype('<u2'),expected))
    if capture_state:
        all_wires = km.array([km.q(i) for i in range(circuit.num_qubits)])
        result['quantum_sha256'] = digest_array(sim.read_across_shots(all_wires))
    return result


def ordered(fn, tasks, workers, label, path):
    results = []
    temporary = path.with_suffix(path.suffix+'.in-progress')
    with ThreadPoolExecutor(max_workers=workers) as group, temporary.open('w',encoding='utf-8',newline='\n') as stream:
        for j,row in enumerate(group.map(fn,tasks),1):
            results.append(row)
            stream.write(json.dumps(row,separators=(',',':'))+'\n')
            stream.flush()
            if j % 16 == 0 or j == len(tasks):
                print(label,j,'/',len(tasks),flush=True)
    temporary.replace(path)
    return results


def raw_panels(args,runtime,circuit):
    wires = match_interface(circuit)
    using_stock = runtime is km

    def paired(task):
        start,data,measurement = task
        sy,masks,expected = ordinary(data)
        return dict(start=start, sample_seed=str(data), measurement_seed=str(measurement),
                    **raw_batch(runtime,circuit,wires,sy,masks,expected,measurement,stock=using_stock))

    def synthetic(task):
        group,repetition = task
        sy,masks,expected,_ = forced(group)
        measurement = 8110357 + 8191 * group + repetition
        return dict(batch=group,repetition=repetition,measurement_seed=str(measurement),
                    **raw_batch(runtime,circuit,wires,sy,masks,expected,measurement,stock=using_stock))

    ordered(paired, seed_pairs(BASE_SHA,'',args.batches),args.workers,'paired',args.out/'paired.jsonl')
    forced_tasks = [(i,repeat) for i in range(4) for repeat in (0,1)]
    ordered(synthetic,forced_tasks,args.workers,'forced',args.out/'forced.jsonl')


def stock_witness(args):
    c = load_zip(args.tape,args.sha256,args.member or '-')
    canonical = canonical_sha256(c)
    if canonical != args.sha256:
        raise ValueError(f'canonical identity differs: {canonical}')
    wires = match_interface(c)
    rows = []
    for salt in SALTS:
        for start,data,measurement in seed_pairs(canonical,salt,2):
            sy,masks,expected = ordinary(data)
            row = raw_batch(km,c,wires,sy,masks,expected,measurement,stock=True)
            rows.append(dict(salt=salt,start=start,sample_seed=str(data),measurement_seed=str(measurement),**row))
            print('stock',repr(salt),start,{k:row[k] for k in ['value','phase','paid']},flush=True)
    json_write(args.out/'stock.json',dict(sha256=canonical,qubits=c.num_qubits,instructions=len(c),rows=rows))
    del c
    gc.collect()


def official_replay(args,runtime,circuit):
    witness = json.loads((args.out/'stock.json').read_text(encoding='utf-8'))
    if witness['sha256'] != args.sha256 or witness['qubits'] != circuit.num_qubits or witness['instructions'] != len(circuit):
        raise ValueError('stock canonical witness is from a different KMB')
    # All downstream verifier arithmetic and scoring, including failure
    # threshold and official seed generation, are the pinned source code.
    def canonical(c):
        if c is not circuit:
            raise ValueError('canonical witness used on the wrong runtime object')
        return args.sha256
    official._circuit_sha256 = canonical
    official.km = runtime
    official.to_bits = bits_low_memory
    # The algorithmic depth helper can materialise a second multi-GB buffer
    # on Windows. It is informational and is not used by the scoring rule.
    if runtime is not km:
        circuit.reaction_depth = lambda: None
    outputs = []
    for salt in SALTS:
        tag = 'notebook' if salt else 'default'
        rows = []
        stock = {x['start']:x for x in witness['rows'] if x['salt'] == salt}
        def dispatch(callback,tasks,max_workers):
            def native(task):
                start, sample, measurement = task
                value,phase,paid,counts = callback(task)
                return dict(start=start,sample_seed=str(sample),measurement_seed=str(measurement),
                            value=value,phase=phase,paid=paid,counts=counts)
            nonlocal rows
            rows = ordered(native,tasks,args.workers,'official '+tag,args.out/(tag+'.jsonl'))
            if len(rows) != 400 or len(stock) != 2:
                raise ValueError('missing official or stock batches')
            for row in rows:
                if row['start'] not in stock:
                    continue
                reference = stock[row['start']]
                for key in ('sample_seed','measurement_seed','value','phase','paid','counts'):
                    if row[key] != reference[key]:
                        raise ValueError(f'stock versus threaded native mismatch at {tag}:{row["start"]} {key}')
            return [(r['value'],r['phase'],r['paid'],r['counts']) for r in rows]
        official._run_parallel = dispatch
        started = time.monotonic()
        try:
            result = official.verify(circuit,SPEC,salt=salt,max_workers=args.workers)
        except AssertionError as exc:
            result = dict(status='FAIL',diagnostic=str(exc))
        if len(rows) != 400:
            raise RuntimeError('incomplete verifier dispatch')
        value = sum(row['value'] for row in rows)
        phase = sum(row['phase'] for row in rows)
        paid = sum(row['paid'] for row in rows)
        outputs.append(result | dict(salt=salt,circuit_sha256=args.sha256,shots=102400,batches=400,width=circuit.num_qubits,
            value_errors=value,phase_errors=phase,paid_total=paid,mean_paid=paid/102400,
            effective_error_rate=official.clopper_pearson_upper_bound(value+phase,102400,official.DEFAULT_LOG2_DELTA),
            seed_pairs_sha256=digest_array(np.array([[int(r['sample_seed']).to_bytes(32,'little'),
                                                     int(r['measurement_seed']).to_bytes(32,'little')] for r in rows],dtype='S32')),
            elapsed_seconds=time.monotonic()-started))
        print('official result',tag,outputs[-1],flush=True)
        json_write(args.out/'official.json',outputs)


def read_lines(path):
    return [json.loads(line) for line in path.read_text(encoding='utf-8').splitlines()]


def compare(reference_dir,candidate_dir):
    reference_meta = json.loads((reference_dir/'run.json').read_text(encoding='utf-8'))
    candidate_meta = json.loads((candidate_dir/'run.json').read_text(encoding='utf-8'))
    if reference_meta['sha256'] != BASE_SHA:
        raise ValueError('paired reference SHA differs')
    total = {}
    for tag in ('paired','forced'):
        a = read_lines(reference_dir/(tag+'.jsonl'))
        b = read_lines(candidate_dir/(tag+'.jsonl'))
        for first,second in zip(a,b,strict=True):
            for key in ('input_sha256','measurement_seed','sample_seed','start','batch','repetition'):
                if first.get(key) != second.get(key):
                    raise ValueError(f'paired replay input or RNG differs at {key}')
        counts = {field:{key:sum(row[key] for row in data) for key in ('value','syndrome','ancilla','phase','mask','paid')}
                  for field,data in [('baseline',a),('candidate',b)]}
        total[tag] = dict(shots=LANES*len(a), **counts)
        for key in ('baseline','candidate'):
            counts[key]['mean_paid'] = counts[key]['paid']/total[tag]['shots']
        old = np.stack([unpack_hex(row['error_bits']) for row in a])
        new = np.stack([unpack_hex(row['error_bits']) for row in b])
        total[tag].update(fixed=int((old & ~new).sum()),introduced=int((~old & new).sum()))
        if tag == 'forced':
            total[tag]['groups'] = []
            labels = ['weight35 first34 plus one (A)','weight35 first34 plus one (B)',
                      'weight34 first33 plus one','weight17 first16 plus one','singleton outside',
                      'weight34 inside','weight35 first33 plus two','zero']
            for group,label in enumerate(labels):
                sl = slice(32*group,32*(group+1))
                total[tag]['groups'].append(dict(label=label,shots=len(a)*32,
                    old_errors=int(old[:,sl].sum()),new_errors=int(new[:,sl].sum()),
                    fixed=int((old[:,sl] & ~new[:,sl]).sum()),introduced=int((~old[:,sl] & new[:,sl]).sum())))
    result = dict(baseline_sha256=reference_meta['sha256'],candidate_sha256=candidate_meta['sha256'],
                  input_seed_reference_sha256=BASE_SHA,**total)
    json_write(candidate_dir/'comparison.json',result)
    print(json.dumps(result),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('paired','candidate','stock','official','compare'))
    parser.add_argument('out',type=Path)
    parser.add_argument('--tape',type=Path)
    parser.add_argument('--member')
    parser.add_argument('--sha256')
    parser.add_argument('--baseline',type=Path)
    parser.add_argument('--batches',type=int,default=100)
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--stock-full',action='store_true',help='use the original Python KickMix Simulator for full panels')
    parser.add_argument('--engine',type=Path,default=HERE/'score_native256.dll')
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    if args.mode == 'compare':
        compare(args.baseline,args.out)
        return
    if version('kickmix') != '1.0.0' or sha(Path(official.__file__)) != VERIFIER_SHA:
        raise ValueError('KickMix or verifier is not the pinned version')
    probe = np.arange(4096).reshape(16,-1)
    if not np.array_equal(bits_low_memory(probe,12),official.to_bits(probe,12)):
        raise ValueError('word unpacking changed the verifier bit order')
    if args.mode == 'stock':
        stock_witness(args)
        return
    if not args.stock_full and sha(args.engine) != ENGINE_SHA:
        raise ValueError('native adapter digest differs from the validated engine')
    c = (load_zip(args.tape,args.sha256,args.member or '-') if args.stock_full
         else TapeShape(args.tape,args.member))
    if c.num_qubits != 889:
        raise ValueError('expected the 889Q full circuit')
    print('loading',args.sha256,c.num_qubits,len(c),flush=True)
    engine = nullcontext(km) if args.stock_full else Runtime(args.engine,args.tape,c,args.sha256,args.member)
    with engine as rt:
        print('loaded',args.sha256,flush=True)
        json_write(args.out/'run.json',dict(sha256=args.sha256,width=c.num_qubits,
            instructions=len(c),kickmix='1.0.0',numpy=np.__version__,
            engine_sha256=None if args.stock_full else ENGINE_SHA,
            engine='stock Python bindings' if args.stock_full else 'Windows AVX2 adapter for unmodified native KickMix C++ simulator',
            verifier_sha256=VERIFIER_SHA,static_paid=int(c.operation_statistics().num_toffoli_like)))
        if args.mode in ('paired','candidate'):
            raw_panels(args,rt,c)
            if args.baseline:
                compare(args.baseline,args.out)
        if args.mode in ('official','candidate'):
            official_replay(args,rt,c)


if __name__ == '__main__':
    main()
