"""All-coefficients relaxation for E1, using row replacement via independent QR updates."""
import itertools,json
from pathlib import Path
import argparse
import numpy as np
import scipy.linalg as la
from donor_screen import packed

def run(z,ref,recs,out):
    P=packed(z['angle_words'],z['tree_edges'])
    h=ref['h0'];Q,R=la.qr(P,mode='economic',check_finite=False);n=len(h)
    records=[]
    for idx,rec in enumerate([dict(id=-1,rows=[],words=[]),*recs]):
        qa=Q;ra=R
        if rec['rows']:
            which=np.array(rec['rows']);nextP=packed(np.array(rec['words']),z['tree_edges'])
            for j,k in enumerate(which):
                v=np.zeros(P.shape[1]);v[k]=1
                qa,ra=la.qr_update(qa,ra,nextP[:,j]-P[:,k],v,check_finite=False)
        residual=h-qa@(qa.T@h)
        records.append(dict(id=rec['id'],bank=rec.get('bank'),rows=rec['rows'],lower_mha=float(1000*la.norm(residual))))
    records.sort(key=lambda z:z['lower_mha'])
    selected=next(s for s in recs if s['bank']==14 and s['id']==8)
    A=P.copy();A[:,selected['rows']]=packed(np.array(selected['words']),z['tree_edges'])
    q,r=la.qr(A,mode='economic',check_finite=False);y=h-q@(q.T@h);yn=la.norm(y)
    spectrum=la.svdvals(r,check_finite=False);sigma_min=spectrum[-1];dual=la.norm(A.T@y)
    low=1000*(abs(h@y)-la.norm(h)*dual/sigma_min)/yn
    proof=dict(id=8,formula='(abs(h.y)-norm(h)*norm(A.T@y)/sigma_min(A))/norm(y)',
               qr_e1_mha=float(1000*yn),dual_mha=float(low),sigma_min=float(sigma_min),dual_defect=float(dual),matrix_shape=A.shape)
    out.write_text(json.dumps(dict(records=records,projection_witness=proof),indent=2))
    print(proof);print('eligible',[(s['id'],s['rows'],s['lower_mha'])for s in records if s['lower_mha']<20],flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for k in ('parent','reference','recipes','out'):p.add_argument(k,type=Path)
 a=p.parse_args();run(np.load(a.parent),np.load(a.reference),json.loads(a.recipes.read_text()),a.out)
