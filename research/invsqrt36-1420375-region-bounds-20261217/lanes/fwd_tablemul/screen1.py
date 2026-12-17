# Screen forward deletions in the squaring network / div#2 tail: exact error change on all inputs + angle LP refit.
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
import numpy as np
from heavy import heavy
import evaltool as E

CANDS = [
    ('parent', []),
    ('rowA_round_MAJ->c (del 3916)', [3916]),
    ('rowB_round (del 3995)', [3995]),
    ('rowC_round1 (del 4087)', [4087]),
    ('rowC_round2 (del 4098)', [4098]),
    ('rowD_round1 (del 4241)', [4241]),
    ('rowD_round2 (del 4244)', [4244]),
    ('rowE_round1 (del 4299)', [4299]),
    ('rowE_round2 (del 4300)', [4300]),
    ('rowE_round3 (del 4303)', [4303]),
]
if len(sys.argv) > 1:
    CANDS = json.load(open(sys.argv[1]))
out = []
t0 = time.time()
with heavy('fwd_tablemul screen'):
    ev = E.Evaluator()
    print('parent min margin %.6g  (%.0fs)' % (ev.m0min, time.time() - t0), flush=True)
    for name, dels in CANDS:
        ops = [o for k, o in enumerate(ev.C.ops) if k not in set(dels)]
        cut = E.CUT - sum(1 for k in dels if k < E.CUT)
        err, F, d = ev.err_of(ops[:cut])
        nz = int((d != 0).sum())
        dmax = int(np.abs(d).max()) if nz else 0
        m_raw = float((ev.tol - np.abs(err.astype(np.float64))).min())
        r1 = ev.lp(err, F, const=False)
        r2 = ev.lp(err, F, const=True)
        rec = dict(name=name, dels=dels, n_changed=nz, max_abs_dphase=dmax, raw_min_margin=m_raw,
                   lp_noconst=r1, lp_const=r2,
                   paid_eq_noconst=E.paid_eq(r1.get('true_min'), ev.m0min), paid_eq_const=E.paid_eq(r2.get('true_min'), ev.m0min))
        out.append(rec)
        print('%-34s changed %7d  max|dphase| %.3g  raw %.4g  LP %.4g / const %.4g  -> paid-eq %+.2f / %+.2f  (%.0fs)' % (
            name, nz, dmax, m_raw, r1.get('true_min') or float('nan'), r2.get('true_min') or float('nan'),
            rec['paid_eq_noconst'], rec['paid_eq_const'], time.time() - t0), flush=True)
json.dump(out, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul/screen1_%d.json' % int(time.time()), 'w'), indent=1)
