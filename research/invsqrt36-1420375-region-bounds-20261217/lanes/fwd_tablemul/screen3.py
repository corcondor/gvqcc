# Per-deletion error anatomy on ALL inputs: catastrophic lanes vs ordinary lanes, and how many lanes exceed
# their own parent margin.  (screen1 only showed that every deletion fails; this says by how much and where.)
import sys, json, time
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
import numpy as np
from heavy import heavy
import evaltool as E

DELS = [3916, 3995, 4087, 4098, 4241, 4244, 4299, 4300, 4303,
        3513, 3588, 3657, 3717, 3768, 3810, 3843, 3856, 3867, 3873]
out = []
t0 = time.time()
with heavy('fwd_tablemul screen3'):
    ev = E.Evaluator()
    tol = ev.tol
    m0 = tol - np.abs(ev.e0.astype(np.float64))
    print('parent min margin %.4g ; lanes with margin < 2.5e8: %d ; < 1e9: %d' % (m0.min(), int((m0 < 2.5e8).sum()), int((m0 < 1e9).sum())), flush=True)
    for k in DELS:
        ops = [o for i, o in enumerate(ev.C.ops[:E.CUT]) if i != k]
        err, F, d = ev.err_of(ops)
        df = d.astype(np.float64)
        big = np.abs(df) > 1e12
        nb = int(big.sum())
        xb = (np.nonzero(big)[0] + 1)
        sm = ~big
        ch = (d != 0) & sm
        ratio = np.abs(df[sm]) / tol[sm]
        over = int(((np.abs(df) > m0) & sm & (d != 0)).sum())
        vals, cnt = np.unique(np.abs(d[ch]), return_counts=True)
        o = np.argsort(-cnt)[:4]
        r = ev.lp(np.where(big, 0, err), F, const=True, iters=6)
        rec = dict(op=k, n_changed=int((d != 0).sum()), n_catastrophic=nb, cat_x_max=int(xb.max()) if nb else 0,
                   cat_x_first=xb[:8].tolist(), ordinary_max_ratio_to_tol=float(ratio.max()),
                   ordinary_lanes_beyond_own_margin=over, common_abs_dphase=[(int(vals[i]), int(cnt[i])) for i in o],
                   lp_margin_ignoring_catastrophic=r.get('true_min'))
        out.append(rec)
        print(json.dumps(rec), '(%.0fs)' % (time.time() - t0), flush=True)
json.dump(out, open('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul/screen3_result.json', 'w'), indent=1)
