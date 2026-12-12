"""Enumerate degree-four completions on the nine-wire q9 chart."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path

import numpy as np

from build_joint import extract_words, monomials
from common import tape, write_json
from csa_search import basis, lin, solve, span
from loan13 import SHA
from rational_chart import COARSE, columns


def certify(words):
    coords=COARSE[:9]
    mask=sum(1<<q for q in [*coords,9])
    support=np.unique(words&mask)
    x=columns(support,coords)
    f=columns(support,[9])[0]
    one=(1<<len(support))-1
    terms=monomials(len(coords),4)
    truth=[]
    for t in terms:
        value=one
        for j,c in enumerate(x):
            if t>>j&1:
                value &= c
        truth.append(value)
    pivots,kernel=basis(truth)
    a=solve(pivots,f)
    assert a is not None and len(kernel)==2
    pairs=monomials(len(coords),2)
    pairs=[t for t in pairs if t.bit_count()==2]
    ranks=[]
    for offset in span(kernel):
        polynomial=a^offset
        assert lin(truth,polynomial)==f
        leading={t for j,t in enumerate(terms) if polynomial>>j&1 and t.bit_count()==4}
        matrix=[sum(1<<j for j,s in enumerate(pairs) if not r&s and (r|s) in leading) for r in pairs]
        ranks.append(len(basis(matrix)[0]))
    return {"qubits":coords,"chart_words":len(support),"D4_rank":len(pivots),
            "D4_nullity":len(kernel),"contraction_ranks":ranks,
            "min_decomposable_quartics":(min(ranks)+5)//6}


if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("parent",type=Path)
    cli.add_argument("receipt",type=Path)
    args=cli.parse_args()
    _,rows=tape(args.parent,SHA)
    write_json(args.receipt,certify(extract_words(rows)))
