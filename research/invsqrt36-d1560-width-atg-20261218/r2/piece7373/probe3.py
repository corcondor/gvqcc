import sys, os, json, itertools
import numpy as np
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
from heavy import heavy
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')

Qa=np.load('Qa.npy'); Qb=np.load('Qb.npy')
u=S.unpack
ref_entry = {q:u(Qa[q]) for q in range(36)}
refD = u(Qb[24]) ^ u(Qa[24])

# ---- branch independence of the entry state at op 7373 and of Delta ----
with heavy('p7373-probe3'):
    for sd in (1,2,3):
        o = S.rand_outcomes(C, seed=sd)
        r = S.replay(C, outcomes=o, snap_ops=(7373,7400))
        Aq=r['snaps'][7373]; Bq=r['snaps'][7400]; del r
        same_all = all(np.array_equal(u(Aq[q]), ref_entry[q]) for q in range(36))
        sameD = np.array_equal(u(Bq[24])^u(Aq[24]), refD)
        print('seed',sd,'entry state identical:',same_all,' Delta identical:',sameD)
        if sd==1:
            np.save('Qa_s1.npy',Aq); np.save('Qb_s1.npy',Bq)
        del Aq,Bq
