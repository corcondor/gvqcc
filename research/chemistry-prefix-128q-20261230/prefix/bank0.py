"""One free old product added to a seven-element circuit at bank zero."""
from itertools import combinations
import json, sys
from pathlib import Path
import numpy as np
from free import parse, basis, split, rectangle, cycles, rows, xor, sha


def possible(m, p):
    # Test both sides of the column partition. Each row is one of two types.
    labels = set(zip(m,p))
    for b in range(0,256,2):
        left = 255 ^ b
        anchor = b & -b
        def right(x):
            return (x & b) ^ (b if x & anchor else 0)
        # If the active side is left, (right(m),left(m+p)) is constant.
        # If the active side is right, (left(m),right(m+p)) is constant.
        a0 = b0 = missing_a = missing_b = None
        for x,y in labels:
            a = right(x) | ((x^y) & left)
            z = (x & left) | right(x^y)
            if a0 is None:
                a0,b0 = a,z
            if a != a0:
                missing_b = z if missing_b in (None,z) else -1
            if z != b0:
                missing_a = a if missing_a in (None,a) else -1
            if missing_a == missing_b == -1:
                break
        else:
            return True
    return False


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    root=Path(sys.argv[1])
    old=json.loads(Path(__file__).with_name('record.json').read_text())
    bank=old['banks'][0]
    assert bank['bank']==0 and not bank['unresolved']
    kmb=root/'angle_k_0.kmb'
    assert sha(kmb)==bank['sha256'] and sha(root/'submission.npz')==old['submission_sha256']
    words=np.load(root/'submission.npz',allow_pickle=False)['angle_words']
    _, F, G = parse(kmb,words,0)
    grid = rectangle(split(F)[0],0)
    A=[cycles(grid,a&b) for a,b,_ in G]
    pats=[[0]+rows([0]+x,len(grid)-1) for x in A]
    raw=0
    n=0
    remaining=[]
    for I in bank['excluded']:
        if len(I)!=7: continue
        for z in range(len(A)):
            if z in I:continue
            n+=1
            for size in [2,4,6]:
                for J in combinations(I,size):
                    M=[xor(A[i][j] for i in J) for j in range(7)]
                    raw+=1
                    mode=[]
                    if len(basis(M))<=2: mode.append('bare')
                    if len(basis([x^y for x,y in zip(M,A[z])]))<=2: mode.append('plus')
                    if possible([0]+rows([0]+M,len(grid)-1),pats[z]):mode.append('product')
                    if mode:remaining.append([I,z,J,mode])
    print(json.dumps(dict(sets=n,tests=raw,remaining=remaining),indent=2))
