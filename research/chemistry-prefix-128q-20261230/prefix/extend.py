"""Exact cycle-matrix certificates for the supplied A9G2 angle banks."""
import json
import sys
import subprocess
from math import comb
from pathlib import Path

import numpy as np
from cycle_data import bits, parse, put, rows, split

if not __debug__:
    raise RuntimeError("Run without -O. Assertions are certificate checks.")


from free import sha, xor

def certificate(U0, X, Y, S):
    # Any linear projection suffices if all projected syndromes are distinct.
    masks = [7323551227072282766, 16761178672061820402, 5445215452823676573,
             17427471138137466380, 18232082482904275265, 14087456188509585724,
             5218386359825447531]

    def project(v):
        return (v & ((1 << 64) - 1)) ^ xor(masks[i] for i in bits(v >> 64))

    piv, kernel = {}, []
    for i, v in enumerate([*U0, *X, *Y]):
        added, w = put(piv, v, 1 << i)
        if not added:
            kernel.append(w >> len(U0))
    n = len(X)
    H = rows(kernel, 2*n)
    lines = "".join(f"{s} {project(H[i])} {project(H[n+i])}\n"
                    for i, s in enumerate(S))
    run = subprocess.run([Path(__file__).resolve().with_name("distance8")],
                         input=lines, text=True, capture_output=True, check=True)
    count, *dependencies = run.stdout.splitlines()
    assert int(count) == sum(comb(n, i) * 3**i for i in range(5))

    return int(count), [list(map(int, line.split())) for line in dependencies]


if __name__ == "__main__":
    root=Path(sys.argv[1])
    words = np.load(root/'submission.npz', allow_pickle=False)['angle_words']
    old=json.loads(Path(__file__).with_name('record.json').read_text())
    assert sha(root/"submission.npz")==old["submission_sha256"]
    records=[]
    for record in old['banks']:
        k=record['bank']
        path=root/f'angle_k_{k}.kmb'
        assert sha(path)==record['sha256']
        total,F,G=parse(path,words,k)
        U0,_=split(F[:47])
        X,Y,S=zip(*G)
        n=len(X)
        count,deps=certificate(U0,X,Y,S)
        assert sorted(record['unresolved'][i]['indices'] for i in range(len(record['unresolved'])))==sorted(x for x in deps if x not in record['excluded'])
        assert all(x in deps for x in record['excluded'])
        row={}
        for m in (7,8):
            nonmin=sum(comb(n-len(I),m-len(I)) for I in deps if len(I)<m)
            mindep=sum(len(I)==m for I in deps)
            row[m]=dict(total=comb(n,m),nonminimal=nonmin,minimal=mindep,independent=comb(n,m)-nonmin-mindep)
        records.append(dict(bank=k,distinct=count,extension=row))
        print(records[-1],file=sys.stderr,flush=True)
    print(json.dumps(records,indent=2))
