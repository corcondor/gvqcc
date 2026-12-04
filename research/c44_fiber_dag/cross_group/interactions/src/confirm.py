"""Recompute screening quantities directly for the two selected maps."""
import json,sys
from pathlib import Path
import numpy as np
from scipy import linalg as la
from donor_screen import packed
parent,refs,maps,dest=map(Path,sys.argv[1:5]);z=np.load(parent);ref=np.load(refs);look=np.load(maps/'maps.npz');records=json.loads((maps/'rank.json').read_text())['top']
out=[]
P=packed(z['angle_words'],z['tree_edges']);ws=z['W']
for i in [2759,11009]:
    rec=next(x for x in records if x['id']==i);r=rec['row'];g=(r-76)//127
    A=P.copy();A[:,r]=packed(look['words'][i:i+1],z['tree_edges'])[:,0]
    QQ=la.qr(A,mode='economic')[0];hh=ref['h0'];one=1e3*la.norm(hh-QQ@(QQ.T@hh))
    D=A[:,76:].reshape(len(hh),9,127).transpose(1,0,2)
    old=P[:,76:].reshape(len(hh),9,127).transpose(1,0,2)
    newX=old@ws;q=la.qr(D[g],mode='economic')[0];newX[g]=q@(q.T@newX[g]);xx=np.concatenate(list(newX),axis=1)
    two=1e3*la.norm(xx@xx.T-ref['F'])
    assert abs(rec['floor']-one)<2e-6 and abs(rec['projected_e2']-two)<2e-7
    out.append(dict(id=i,row=r,e1_qr_mha=one,e2_dense_mha=two,e1_fast_mha=rec['floor'],e2_fast_mha=rec['projected_e2']))
dest.write_text(json.dumps(out,indent=2))
