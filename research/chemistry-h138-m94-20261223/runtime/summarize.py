"""Reconcile immutable 15-bank ANGLE artifacts across V9 and both salts."""
import json
import math
from fractions import Fraction
from pathlib import Path
import sys
from ANGLE.Validation.exact import sha, ensure, digest, NPZ, WORDS

PARENT_PAID = (233, 224, 201, 196, 201, 224, 201, 224, 201, 195, 196, 224, 201, 196, 196)
PARENT_SCORE = 240065554.11545715
PRIOR_SCORE = 239913709.995207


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
        if p != PARENT_PAID[k]:
            edits[k] = {'paid':float(p), 'parent':PARENT_PAID[k], 'delta':float(p-PARENT_PAID[k])}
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
        ensure(v['angles_toffoli_per_pass']==paid and r['toffoli_count']==6422+2*paid, 'paid mismatch')
        ensure(all(r[key]==exact[key] for key in ('reaction_depth','num_ops')), 'schedule mismatch')
        ensure(math.isfinite(r['score']) and math.isclose(r['score'],r['lambda_eff']*r['num_qubits']*r['toffoli_count'],rel_tol=1e-12), 'unexpected cost')
        tests[label] = {k:r[k] for k in ('verified_shots','score','toffoli_count','num_qubits','lambda_eff')}
    worst=max(t['score'] for t in tests.values())
    improved=[k for k in (1,5,7,11) if Fraction(rows[k]['paid'])==222]
    return dict(status='PASS',submission_sha256=ident,paid=float(paid),angle_width=exact['max_angle_width'],
        delta_paid_from_697=float(paid-3113),banks_changed_paid_from_697=edits,
        banks_at_222=improved,number_at_222=len(improved),paid_saved_by_224_to_222=2*len(improved),
        other_paid_saved_from_697=float(3113-paid-2*len(improved)),
        tests=tests,delta_worst_score_from_697=worst-PARENT_SCORE,
        delta_paid_from_3109=float(paid-3109),delta_worst_score_from_3109=worst-PRIOR_SCORE,
        below_240M=worst<240000000,at_most_3111_paid=paid<=3111,
        total_verified_shots=sum(r['verified_shots'] for r in tests.values()),
        **{k:exact[k] for k in ('num_ops','reaction_depth','transitions','all_histories','hmr_per_pass')})


if __name__ == '__main__':
    print(json.dumps(summarize(Path(sys.argv[1]),Path(sys.argv[2])),indent=2))
