"""Verify the parity witnesses without rebuilding the elimination basis."""
from scan import R,SHA,n,trajectory,NCCZ
from pathlib import Path
from collections import defaultdict
import base64,zlib,json,sys

def readproof(rows,terms):
    blob=Path("proof").read_bytes()
    matrix=Path("log").read_text().splitlines()
    assert len(blob)==n//8*len(terms) and len(matrix)==len(terms)
    proof=[]
    for i,(cut,j,m,v) in enumerate(terms):
        k,t,r,rank,pivot=map(int,matrix[i].split())
        assert k==i and t==cut
        if pivot<0:continue
        word=int.from_bytes(blob[i*n//8:(i+1)*n//8],"little")
        assert (word&v).bit_count()%2
        z=base64.b64encode(zlib.compress(word.to_bytes(n//8,'big'),9)).decode('ascii')
        proof.append(dict(term=i,ccz=j,cut=cut,monomial=m,rank=rank,
                          support=word.bit_count(),parity_zlib_base64=z))
    return proof

def verify(rows,terms,proof):
    columns=defaultdict(dict)
    for t,j,m,w in terms:columns[tuple(m)][j]=w
    gates=sorted({z[1] for z in terms})
    assert len(gates)==NCCZ
    pivots={}
    def reduce(c):
        while c and c.bit_length() in pivots:c^=pivots[c.bit_length()]
        return c
    for witness in proof:
        t,j,m,w=terms[witness['term']]
        assert j==witness['ccz'] and t==witness['cut']
        assert list(map(tuple,witness['monomial']))==m
        word=int.from_bytes(zlib.decompress(base64.b64decode(witness['parity_zlib_base64'])),'big')
        assert word.bit_count()==witness['support']
        assert (word&w).bit_count()%2
        for cut,a in rows:
            if cut<t:break
            assert not ((word&a).bit_count()%2), (cut,t,j)
        c=sum(1<<gates.index(k) for k,u in columns[tuple(m)].items() if (word&u).bit_count()%2)
        c=reduce(c)
        if c:pivots[c.bit_length()]=c
    fixed=[j for k,j in enumerate(gates) if not reduce(1<<k)]
    return dict(circuit_sha256=SHA,sample_inputs=n,ccz_count=len(gates),
                nonzero_anf_terms=len(terms),free_generators=len(rows),
                separating_witnesses=len(proof),single_deletions_rejected=len({w["ccz"] for w in proof}),joint_constraint_rank=len(pivots),
                ruled_out_for_joint_deletion=fixed,
                not_ruled_out=sorted(set(gates)-set(fixed)),
                repeated_13x3_ruled_out=sum(9291<=j<=10805 for j in fixed),
                status='PASS')

if __name__=='__main__':
    rows,terms=trajectory()
    if '--create' in sys.argv:
        proof=readproof(rows,terms)
        Path('witnesses.json').write_text(json.dumps(proof,indent=2)+'\n')
    else:proof=json.loads((R/'witnesses.json').read_text())
    result=verify(rows,terms,proof)
    if '--create' in sys.argv:Path('dual.json').write_text(json.dumps(result,indent=2)+'\n')
    else:assert json.loads((R/'dual.json').read_text())==result
    print(result)
