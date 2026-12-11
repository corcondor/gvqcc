"""Bit-sliced check of the retained inverse and all independent HMR coefficients."""
import sys
sys.dont_write_bytecode=True
import wr
import phase as p
import tower as t
from pathlib import Path
import json
HERE=Path(__file__).resolve().parent
def main():
    # z is the square root of W(x). Evaluate every z with D*=0 and D*=1.
    # Also verify the zero detector on all possible D* values.
    xs=list(range(4096))
    z=xs*2+[1]*4096
    d=[0]*4096+[1]*4096+xs
    N=len(z);one=(1<<N)-1
    initial=[0]*872
    def write(base,n,values):
        for j in range(n):
            initial[base+j]=sum(1<<i for i,v in enumerate(values) if (v>>j)&1)
    write(420,12,[p.fi[x] for x in z]);write(0,12,d)
    state=initial[:]
    left,right,budget=wr.core()
    def run(gates):
        debt=None;count=0
        for k,*args in gates:
            i=args[0]
            if k==17:state[i]^=one
            elif k==33:state[args[1]]^=state[i]
            elif k==49:state[args[2]]^=state[i]&state[args[1]]
            elif k==80:
                assert args[1]==wr.B and not debt
                debt=state[i];count+=1;state[i]=0
            elif k==144:
                assert args[1]==wr.B and debt is not None
                debt^=state[i]
            elif k==160:
                assert args[2]==wr.B and debt is not None
                debt^=state[i]&state[args[1]]
            else:raise ValueError(k)
        assert not debt
        return count
    assert run(left)==0
    for i,zi in enumerate(z):
        root=(state[850]>>i)&1
        assert root==(d[i]==0)
        r=p.xor(h for j,h in enumerate(t.H) if (state[866+j]>>i)&1)
        ae=p.m(p.power(zi,64),r)
        expected=p.inverse(zi) if root and zi else 0
        assert ae==expected
        assert p.m(ae,ae)==(p.inverse(p.m(zi,zi)) if root and zi else 0)
    outcomes=run(right)
    assert outcomes==32 and state==initial
    # Decode each public-controlled CZ into its 12-bit basis value and compare
    # with the field multiplication of independent inputs.
    basis_terms=0
    for x in range(1,4096):
        table=[[0]*6 for _ in range(12)]
        for op,i,j,c in wr.phase(x):
            assert op==160 and c//12==p.LG[x]
            table[i-420][j-866]^=1<<(c%12)
        for i,f in enumerate(p.F):
            for j,h in enumerate(t.H):
                v=p.m(p.power(f,64),h)
                assert p.m(table[i][j],p.m(x,x))==p.m(v,v)
                basis_terms+=1
    out=dict(scope="Local Boolean and mask checks for wr.py. No raw decoder.",denominator_root_pairs=8192,
             additional_zero_detector_inputs=4096,hmr_per_point=outcomes,hmr_coefficients=N*outcomes,
             phase_bilinear_coefficients=basis_terms,paid_per_point=budget,errors=0)
    print(out);(HERE/'local_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
