# Same inputs, different measurement seeds: if the output phase changes, some measurement debt is unpaid.
# Prepended by mkseed.py: SRC_NAME, SRC_SHA_PREFIX, NBATCH, SEEDS.  Nothing is submitted.
import zstandard

comp = find_comp()
RT = '/tmp/rt'
os.makedirs(RT, exist_ok=True)
for p in glob.glob(comp + '/**/kickmix*.so', recursive=True):
    shutil.copy(p, RT)
sys.path[:0] = [RT, os.path.join(comp, 'verifiers', 'dqi')]
import numpy as np
import kickmix as km
import verify_submission_dqi as V

hit = glob.glob('/kaggle/input/**/' + SRC_NAME, recursive=True)
assert hit, 'source circuit not found'
src = os.path.join(TMP, 'src.kmb')
with open(hit[0], 'rb') as a_, open(src, 'wb') as b_:
    zstandard.ZstdDecompressor().copy_stream(a_, b_)
sha = sha256_file(src)
assert sha.startswith(SRC_SHA_PREFIX), sha
log('sha', sha[:16])
c = km.Circuit.from_file(src, format='kmb')
log('loaded', c.num_qubits, c.num_bits)

spec = V.ProblemSpecDQI.benchmark_instance()
tables = V.FieldTables(km.GF2Field(spec.degree))
probs = V.optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
syndrome_qubits, mbuc_bits, ancilla_qubits = V.validate_registers(c, spec)
sa, ma = km.array(syndrome_qubits), km.array(mbuc_bits)

B = 256
report = {'sha256': sha, 'seeds': SEEDS, 'batches': []}
tot = dict(shots=0, varying=0, value_any=0, errors_by_seed=[0] * len(SEEDS))
for bi in range(NBATCH):
    rng = np.random.default_rng(777000 + bi)
    syn, mbuc, ph = V.sample_shots(spec, tables, rng, B, probs)
    sbits, ebits = V.to_bits(syn, spec.degree), V.to_bits(mbuc, spec.degree)
    phases, vals, paid = [], [], []
    for s in SEEDS:
        sim = km.Simulator(batch_size=B, debug_print=False, counting_operations=True, seed=s * 1000003 + bi)
        sim.use_same_registers_as(c)
        sim.write_across_shots(sa, sbits)
        sim.write_across_shots(ma, ebits)
        sim.do(c)
        flipped = np.asarray(sim.read_phase_flipped_across_shots()).astype(bool)
        diff = np.asarray(sim.read_across_shots(sa)) ^ sbits
        junk = np.asarray(sim.read_across_shots(ancilla_qubits))
        verr = diff.any(axis=0) | junk.any(axis=0)
        st = sim.operation_statistics()
        phases.append(flipped)
        vals.append(verr)
        paid.append(float(st.num_toffoli_like) / B)
    P = np.stack(phases)
    ve = np.stack(vals).any(axis=0)
    varying = (P.any(axis=0) & ~P.all(axis=0)) & ~ve
    errs = [int(((p ^ ph) & ~ve).sum()) for p in P]
    row = {'batch': bi, 'varying_shots': int(varying.sum()), 'value_error_shots': int(ve.sum()),
           'phase_errors_by_seed': errs, 'paid_by_seed': paid}
    report['batches'].append(row)
    tot['shots'] += B
    tot['varying'] += row['varying_shots']
    tot['value_any'] += row['value_error_shots']
    tot['errors_by_seed'] = [a + b for a, b in zip(tot['errors_by_seed'], errs)]
    report['total'] = tot
    with open(os.path.join(OUT, 'seedvar.json'), 'w') as f:
        json.dump(report, f, indent=1)
    log(json.dumps(row))
log('TOTAL', json.dumps(tot))
