"""Paired check of our DQI 24e9d894 (r3262) against the public 4b572141 it was rewritten from, with the unchanged
official kickmix.  Part 1: the weight-35 input that an earlier replay says 24e9d894 gets wrong.  Part 2: the same random
inputs through both circuits; list every shot where either fails."""
import glob, hashlib, json, os, shutil, sys, time, multiprocessing as mp
import numpy as np

G88_HASH = '2a91d293cbe5d182437a8c24f5d69a3ac5d437421ba50fae7fdad994e20d06b7'
LANE100_SYNDROMES = [3880,256,2155,46,3513,1166,335,2772,3281,1510,568,2037,2052,3276,2613,2423,2043,807,3077,2322,1360,67,2735,1197,2486,3815,3781,4074,2777,805,1454,2357,1899,2877,4049,4017,2381,13,2835,3341,846,2970,843,2649,836,1347,3356,942,4044,2414,2102,790,3655,2708,2788,296,134,2594,2822,3109,3024,1716,3892,4038,2727,1662,2045,686,1781,2428]
BUDGET_SECONDS = 9000

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()

so = glob.glob('/kaggle/input/**/kickmix*.so', recursive=True)
ver = glob.glob('/kaggle/input/**/verifiers/dqi/verify_submission_dqi.py', recursive=True)
os.makedirs('/tmp/rt', exist_ok=True)
for p in so:
    shutil.copy(p, '/tmp/rt/')
sys.path.insert(0, '/tmp/rt')
sys.path.insert(0, os.path.dirname(os.path.dirname(ver[0])))
import kickmix as km
from dqi import verify_submission_dqi as v
print('verifier sha', sha(ver[0]), flush=True)
spec = v.ProblemSpecDQI.benchmark_instance(num_shots=400 * 256)
tables = v.FieldTables(km.GF2Field(spec.degree))
wp = v.optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2

def load(pattern, prefix):
    hits = glob.glob(pattern, recursive=True)
    assert len(hits) == 1, (pattern, hits)
    s = sha(hits[0])
    print(prefix, s, flush=True)
    assert s.startswith(prefix)
    c = km.Circuit.from_file(hits[0], format='kmb')
    sq, bits, anc = v.validate_registers(c, spec)
    return (c, km.array(sq), km.array(bits), anc)

A = load('/kaggle/input/**/gvqcc-claude-pubbase/**/dqi.kmb', '4b5721411adc239f')
B = load('/kaggle/input/**/gvqcc-claude-r3262/**/package/dqi.kmb', '24e9d894b98af548')

def run(circ, syn, mb, ph, sim_seed):
    c, s_arr, m_arr, anc = circ
    sim = km.Simulator(batch_size=len(syn), debug_print=False, counting_operations=True, seed=sim_seed)
    sim.use_same_registers_as(c)
    inp = v.to_bits(syn, spec.degree)
    sim.write_across_shots(s_arr, inp)
    sim.write_across_shots(m_arr, v.to_bits(mb, spec.degree))
    sim.do(c)
    out = sim.read_across_shots(s_arr)
    junk = sim.read_across_shots(anc).any(axis=0) if len(anc) else np.zeros(len(syn), bool)
    val = (out ^ inp).any(axis=0) | junk
    phase = (sim.read_phase_flipped_across_shots() ^ ph) & ~val
    return val, phase, out

seeds = np.random.SeedSequence(int(G88_HASH, 16), pool_size=8).generate_state(8 * 400, dtype=np.uint64).reshape(-1, 2, 4)
rng_seed = int.from_bytes(seeds[176, 0].tobytes(), 'little')
sim_seed = int.from_bytes(seeds[176, 1].tobytes(), 'little')
syn, mb, ph = v.sample_shots(spec, tables, np.random.default_rng(rng_seed), 256, wp)
wts = np.random.default_rng(rng_seed).choice(len(wp), size=256, p=wp)
print('PART1 lane100 weight', int(wts[100]), 'syndromes match recorded:', syn[100].tolist() == LANE100_SYNDROMES, flush=True)
for seed in (sim_seed, 1, 2):
    for name, circ in (('4b572141', A), ('24e9d894', B)):
        val, phase, _ = run(circ, syn, mb, ph, seed)
        print('PART1 %s seed=%s lane100 value_error=%s phase_error=%s batch_value=%d batch_phase=%d' % (
            name, str(seed)[:8], bool(val[100]), bool(phase[100]), int(val.sum()), int(phase.sum())), flush=True)

print('PART1 done', flush=True)
