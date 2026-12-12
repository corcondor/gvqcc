"""Small explicit linear-rank witness for the exit-only repair model."""
from argparse import ArgumentParser
from pathlib import Path

from common import sym,tape,write_json
from loan13 import SHA

ENTRY,EXIT=11034,11187


def witness(parent):
    _,rows=tape(parent,SHA)
    state=sym.State()
    state.apply(rows[:ENTRY])
    old,zero=state.fork(),state.fork()
    zero.q[9]={}
    for s in (old,zero):
        s.apply(rows[ENTRY:EXIT])
        assert all(not f or f.keys()=={frozenset()} for f in s.q)
    originals=[f.get(frozenset(),0) for f in old.q]
    zeroes=[f.get(frozenset(),0) for f in zero.q]
    pivots={}
    points=[]
    for c in [sym.ALL,*zeroes,*originals]:
        while c and c.bit_length() in pivots:
            c^=pivots[c.bit_length()]
        if c:
            pivots[c.bit_length()]=c
            points.append(c.bit_length())
    rows=[]
    for x in sorted(points):
        packed=lambda values:sum(((v>>(x-1))&1)<<q for q,v in enumerate(values))
        rows.append((x,packed(zeroes),packed(originals)))

    def rank(width):
        a={}
        for _,z,v in rows:
            c=(1<<width) | z
            if width==72:
                c|=v<<36
            while c and c.bit_length() in a:
                c^=a[c.bit_length()]
            if c:
                a[c.bit_length()]=c
        return len(a)
    dims=rank(36),rank(72)
    assert dims==(33,42) and len(rows)==42
    return {"parent_sha256":SHA,"parent_window":[ENTRY,EXIT],
            "zero_control_span_rank":dims[0],"joint_span_rank":dims[1],
            "minimum_extra_data_products":dims[1]-dims[0],
            "rows_x_zero_control_word_parent_word":[[x,hex(z),hex(v)] for x,z,v in rows]}


if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("parent",type=Path)
    cli.add_argument("receipt",type=Path)
    args=cli.parse_args()
    write_json(args.receipt,witness(args.parent))
