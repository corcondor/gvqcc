"""Reconcile immutable 15-bank ANGLE artifacts across V9 and both salts."""
import json
import math
from fractions import Fraction
from pathlib import Path
import sys
from ANGLE.Validation.exact import sha, ensure, digest, NPZ, WORDS

# Verified parent 04bad74bd7956bb75fe224fa5922d81bd6b71669.
# Per-bank SHA-256, paid, width, command count, reaction depth, and HMRs.
PARENT = (
    ('1090e5b7bcd623356dc1c3b42ebe8a6fba79868926fbac15dd4fd9313dc03df2', 233, 128, 43020, 129, 138),
    ('765aaca85c2df9b6e48a5853f7e1d213e45b86e34ffc3f7669b93207450ab572', 222, 128, 136582, 98, 128),
    ('a08b46b48a5c80379136dc048a9ade0a6711040116671b9b2c915dc3ce04f1ed', 201, 125, 25688, 54, 79),
    ('01d6852dddf8afe3bd788bbe3f6b08e785dd7c391a2de2accdaed36b96347dae', 196, 125, 25264, 53, 79),
    ('57bc4d5f981f4ba63f35622cb7d0ead7d4facafb1c2cea96269541727533e742', 201, 124, 37204, 87, 78),
    ('5b80a28d36a99ec5b1bc3cf13d6b93ede30f4018762810c78487bb34893d54c6', 222, 128, 130562, 102, 128),
    ('a3a6ba3943ed932f20623421098d78a82c86af1f8d0a8ff437b57c4ee7cc26c4', 201, 124, 37658, 85, 78),
    ('480b882fdce2747d08a72d8f238e21c914d54beb94bbac94b6d8908b8d2e378a', 222, 128, 141322, 88, 128),
    ('997e27040598b6761087eca7e5ebd1271f3d30b4c48f7982d6f416991a8c3a27', 201, 124, 36913, 85, 78),
    ('14897d8531dbc8f56100274437f16551091b1c6ed6d5a35aab0579f1c79bbf8e', 195, 125, 24709, 46, 79),
    ('82e3a3699c74fed638581ccd01cda7cebd18610c383ffd91e1b611ae4a16be30', 196, 125, 24518, 48, 79),
    ('ec8b772439de6b85984b050c3e913744641cd30308ec9ac61c483d54aa1677ac', 222, 128, 131312, 100, 128),
    ('310e4204c5e34b5d2eb80d99b004d4a1f747d277e9e819788d14f8951df2885d', 201, 126, 26620, 56, 80),
    ('ed7cfd41fbfd103c0a1917f442b5d566e3411654a01d91f6610f5a77c997d573', 196, 125, 24225, 42, 79),
    ('913ff7e7415f4a98c149e93ce464258d7db48ea3a72d8349cb9d8287c12714f5', 196, 125, 25711, 48, 79),
)
PARENT_DIGEST = "fb1196c1d03138591c8a25c28eb150221d349aeb307fa6050b6b14199a3c6121"
PARENT_SCORE = 239761865.87495688


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def summarize(candidate, out):
    ident = digest(candidate)
    exact = read(out/'exact.json')
    ensure(exact['submission_sha256'] == ident and exact['status']=='PASS', 'wrong V9 input')
    ensure(exact['all_histories'] and exact['transitions']==36570, 'partial V9 verification')
    ensure(exact['npz_sha256']==NPZ and exact['table_sha256']==WORDS, 'input data changed')
    rows = exact['banks']
    ensure([r['bank'] for r in rows]==list(range(15)), 'incomplete banks')
    paid = Fraction()
    edits = {}
    for k,r in enumerate(rows):
        ensure(r['sha256']==sha(candidate/f'angle_k_{k}.kmb') and r['transitions']==2438, 'bank mismatch')
        p = Fraction(r['paid'])
        before, prior, width, ops, depth, hmr = PARENT[k]
        if r['sha256'] != before:
            edits[k] = {
                'paid': float(p), 'parent_paid': prior, 'delta_paid': float(p-prior),
                'width': r['width'], 'parent_width': width,
                'delta_ops': r['ops']-ops, 'delta_depth': r['depth']-depth,
                'delta_hmr': r['hmr']-hmr,
            }
        else:
            ensure((p,r['width'],r['ops'],r['depth'],r['hmr']) ==
                   (prior,width,ops,depth,hmr), 'identical file has different resources')
        paid += p
    ensure(Fraction(exact['angles_toffoli_per_pass'])==paid==exact['decimal_paid'], 'wrong paid sum')
    ensure(sum(r['ops'] for r in rows)==exact['num_ops'] and sum(r['depth'] for r in rows)==exact['reaction_depth'], 'schedule mismatch')
    ensure(max(r['width'] for r in rows)==exact['max_angle_width']<=128, 'width mismatch')
    tests = {}
    for label in ('default','notebook-verification'):
        r = read(out/f'{label}.json')
        ensure(r['status']=='PASS' and r['submission_sha256']==ident, label+' failed')
        ensure(r['verified_shots']==78016 and r['num_circuits']==15 and r['batch_size']==5 and r['brot']==7, 'unexpected sample')
        v = r['resources']
        ensure(r['num_qubits']==405 and v['angles_qubits']==exact['max_angle_width'] and v['angles_within_cap'], 'unsupported resources')
        sample=v['angles_toffoli_per_pass']
        ensure(math.isclose(r['toffoli_count'],6422+2*sample,rel_tol=1e-12), 'paid mismatch')
        if paid.denominator==1:
            ensure(sample==paid,'fixed count mismatch')
        else:
            ensure(math.floor(paid)<=sample<=math.ceil(paid),'sample out of range')
        ensure(all(r[key]==exact[key] for key in ('reaction_depth','num_ops')), 'schedule mismatch')
        ensure(math.isfinite(r['score']) and math.isclose(r['score'],r['lambda_eff']*r['num_qubits']*r['toffoli_count'],rel_tol=1e-12), 'unexpected cost')
        tests[label] = {k:r[k] for k in ('verified_shots','score','toffoli_count','num_qubits','lambda_eff')}
        tests[label]['observed_paid']=sample
    worst=max(t['score'] for t in tests.values())
    ensure(sum(e['delta_paid'] for e in edits.values()) == paid-3105, 'delta mismatch')
    return dict(
        status='PASS', submission_sha256=ident, parent_sha256=PARENT_DIGEST,
        paid=float(paid), exact_paid=str(paid), both_samples_below_3100=all(u['observed_paid']<3100 for u in tests.values()), angle_width=exact['max_angle_width'],
        delta_paid_from_3105=float(paid-3105), changed_banks=edits,
        tests=tests, worst_score=worst, delta_worst_score_from_3105=worst-PARENT_SCORE,
        below_240M=worst < 240000000, below_3100_paid=paid < 3100,
        total_verified_shots=sum(r['verified_shots'] for r in tests.values()),
        **{k:exact[k] for k in ('num_ops','reaction_depth','transitions','all_histories','hmr_per_pass')},
    )


if __name__ == '__main__':
    print(json.dumps(summarize(Path(sys.argv[1]),Path(sys.argv[2])),indent=2))
