"""Regenerate a short dual certificate by exact elimination on a selected panel.
Original InvSqrt circuit builder Syed Asad Ali. See NOTICE and LICENSE.txt.
"""
from check import *


def solve(columns, target):
    table={}
    def reduce(z):
        while z:
            k=z.bit_length()-1
            if k not in table:
                break
            z^=table[k]
        return z
    for v in columns:
        z=reduce(v)
        if z:
            table[z.bit_length()-1]=z
    w=reduce(target)
    if not w:
        raise ValueError('No dual witness on panel')
    u=1<<(w.bit_length()-1)
    # Seed a free coordinate then solve pivot coordinates from low to high.
    for p in sorted(table):
        if (table[p]&u).bit_count()&1:
            u|=1<<p
    assert (u&target).bit_count()&1
    assert not any((u&v).bit_count()&1 for v in table.values())
    return u


def search(path):
    xs=list(range(3023013,3089562))
    slots=[]
    compute(path,xs,slots)
    # Fixed search heuristic. Retain all five-bit words but reduce the
    # dimension of the joint observable space on the selected panel.
    include=sym.ALL
    for i in (9,28,46,50,8,44,20,3,47,48,17,13,1,32,34):
        include &= sym.ALL ^ slots[i]
    for i in (19,27,18,21):
        include &= slots[i]
    panel=[x for i,x in enumerate(xs) if (include>>i)&1]
    f,basis,_=compute(path,panel)
    u=solve(monomials(basis),f)
    return [x for i,x in enumerate(panel) if (u>>i)&1]


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions')
    print(json.dumps(search(Path(sys.argv[1]) if len(sys.argv)>1 else path_default())))
