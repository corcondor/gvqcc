"""Extract rectangle witnesses for affine independence of sign changes.

Input JSON: {"n": ..., "masks": [[], [[0,1]], ...]}. Vertices use 0-based names.
A deficient family may still work for some lengths. No probabilistic claim for
an individual small input is made here.
"""
from itertools import combinations
from pathlib import Path
import json
import sys


def normalize(n, changes):
    masks=[]
    for change in changes:
        edges={tuple(sorted(edge)) for edge in change}
        if len(edges)!=len(change) or any(not 0<=u<v<n for u,v in edges):
            raise ValueError('Expected distinct undirected edges, labeled 0 to n-1')
        masks.append(edges)
    return masks


def tests(n, masks):
    if n<4 or not masks:
        raise ValueError('Need at least four vertices and one mask')
    data=normalize(n,masks)
    def edge(i,j):
        e=(min(i,j),max(i,j))
        return sum(((e in mask) != (e in data[0])) << k for k,mask in enumerate(data[1:]))
    rows={}
    witness=[]
    anchors=set()
    # After normalizing at 0, adjacent star-free edge coordinates differ by
    # one rectangle. A spanning tree of the line graph is enough.
    def rectangles():
        for v in range(3,n):
            yield (0,1,2,v)       # compare 12 with 1v
        for u,v in combinations(range(2,n),2):
            yield (0,u,1,v)       # compare u1 with uv
    for a,b,c,d in rectangles():
        if len(rows)==len(data)-1:
            break
        x=edge(a,c)^edge(a,d)^edge(b,c)^edge(b,d)
        row=x
        while row:
            key=row.bit_length()
            if key not in rows:
                rows[key]=row
                witness.append({'rectangle':[a,b,c,d],'bits':[x>>k&1 for k in range(len(data)-1)]})
                anchors.update([(a,c),(a,d),(b,c),(b,d)])
                break
            row^=rows[key]
    if not anchors:
        anchors.add((0,1))
    return {'affine_rank':len(rows),'independent':len(rows)==len(masks)-1,
            'witnesses':witness,'ordered_anchors':sorted(anchors)}


if __name__=='__main__':
    src=json.loads(Path(sys.argv[1]).read_text())
    print(json.dumps(tests(**src),indent=2))
