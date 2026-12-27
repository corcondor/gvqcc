# Paired check of a new circuit against its reference: official verifier on the same inputs, plus a
# balanced error-weight test (weights 0..35 equally likely) on the same inputs.  Nothing is submitted.
# Prepended by mkpair.py: NEW = (kernel slug, sha prefix), REF = (kernel slug, sha prefix), SALTS = [...].
import zstandard

comp = find_comp()


def fetch(slug, prefix, dst):
    hits = [p for p in glob.glob('/kaggle/input/**/dqi.kmb.zst', recursive=True) if slug in p]
    assert hits, 'no output of ' + slug + ' in ' + str(glob.glob('/kaggle/input/*'))
    with open(hits[0], 'rb') as a_, open(dst, 'wb') as b_:
        zstandard.ZstdDecompressor().copy_stream(a_, b_)
    sha = sha256_file(dst)
    assert sha.startswith(prefix), (slug, sha)
    log('fetched', slug, sha[:16])
    return dst, sha


new_path, new_sha = fetch(NEW[0], NEW[1], os.path.join(TMP, 'new.kmb'))
ref_path, ref_sha = fetch(REF[0], REF[1], os.path.join(TMP, 'ref.kmb'))

salts = list(SALTS) + ['pair-' + os.urandom(4).hex() for _ in range(3)]
official_dqi(new_path, salts, 'new')
official_dqi(ref_path, ['of:%s:%s' % (new_sha, s) for s in salts], 'ref_same_inputs')

RT = '/tmp/rt'
sys.path[:0] = [RT, os.path.join(comp, 'verifiers', 'dqi')]
import numpy as np
import kickmix as km
import verify_submission_dqi as V

spec = V.ProblemSpecDQI.benchmark_instance()
tables = V.FieldTables(km.GF2Field(spec.degree))
uniform = np.ones(spec.max_errors + 1) / (spec.max_errors + 1)
B = 256
out = {}
for tag, path in (('new', new_path), ('ref', ref_path)):
    c = km.Circuit.from_file(path, format='kmb')
    sq, mb, anc = V.validate_registers(c, spec)
    sa, ma = km.array(sq), km.array(mb)
    rows = []
    for bi in range(9):
        rng = np.random.default_rng(424200 + bi)
        syn, mbuc, ph = V.sample_shots(spec, tables, rng, B, uniform)
        rng2 = np.random.default_rng(424200 + bi)
        weights = rng2.choice(len(uniform), size=B, p=uniform)
        sbits, ebits = V.to_bits(syn, spec.degree), V.to_bits(mbuc, spec.degree)
        sim = km.Simulator(batch_size=B, debug_print=False, counting_operations=True, seed=99 + bi)
        sim.use_same_registers_as(c)
        sim.write_across_shots(sa, sbits)
        sim.write_across_shots(ma, ebits)
        sim.do(c)
        flipped = np.asarray(sim.read_phase_flipped_across_shots()).astype(bool)
        diff = np.asarray(sim.read_across_shots(sa)) ^ sbits
        junk = np.asarray(sim.read_across_shots(anc))
        verr = diff.any(axis=0) | junk.any(axis=0)
        perr = (flipped ^ ph) & ~verr
        rows += [[bi, int(i), int(weights[i]), bool(verr[i]), bool(perr[i])]
                 for i in np.flatnonzero(verr | perr)]
    out[tag] = rows
    del c
    by_w = {}
    for r in rows:
        by_w[r[2]] = by_w.get(r[2], 0) + 1
    log('balanced', tag, 'failing shots', len(rows), 'of', 9 * B, 'by weight', json.dumps(dict(sorted(by_w.items()))))
only_new = sorted(set((r[0], r[1]) for r in out['new']) - set((r[0], r[1]) for r in out['ref']))
only_ref = sorted(set((r[0], r[1]) for r in out['ref']) - set((r[0], r[1]) for r in out['new']))
log('failing only in new', len(only_new), only_new[:20], 'only in ref', len(only_ref), only_ref[:20])
with open(os.path.join(OUT, 'balanced.json'), 'w') as f:
    json.dump({'rows': out, 'only_new': only_new, 'only_ref': only_ref}, f)
log('done')
