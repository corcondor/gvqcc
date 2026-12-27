"""Evaluate an unrestricted full-projector-span lower bound for a serialized dictionary."""
from pathlib import Path
import sys,json
import numpy as np
from scipy import linalg as la
from donor_screen import packed

def bound(submission,reference,report):
    z=np.load(submission);h=np.load(reference)['h0']
    A=packed(z['angle_words'],z['tree_edges'])
    Q,R=la.qr(A,mode='economic',check_finite=False)
    r=h-Q@(Q.T@h)
    sigma=la.svdvals(R,check_finite=False)[-1]
    rho=la.norm(A.T@r)
    lower=1000*(abs(h@r)-la.norm(h)*rho/sigma)/la.norm(r)
    result=dict(projection_mha=1000*la.norm(r),dual_lower_mha=lower,
                orthogonality_defect=rho,min_singular_value=sigma,columns=A.shape[1])
    print(result,flush=True);report.write_text(json.dumps(result,indent=2))

if __name__=='__main__':bound(*map(Path,sys.argv[1:4]))
