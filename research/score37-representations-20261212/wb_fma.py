"""Punctured additive-domain Welch--Berlekamp and its reversible input frame."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from pathlib import Path
from random import Random
import json
import sys

PHYSICAL = Path(__file__).resolve().parents[1] / "dqi889-loewner-chart-20261211" / "physical"
sys.path.insert(0, str(PHYSICAL))
import fixtures as oracle
import generate as gates
import native

BITS, LENGTH, WIDTH = 12, 70, 840
ADD = tuple(128 ^ i for i in range(LENGTH))
COSETS = tuple(gates.A) + tuple(gates.B)
mul, power, xor = gates.mul, gates.power, gates.xors


def trim(p):
    p = list(p)
    while p and not p[-1]:
        p.pop()
    return tuple(p)


def plus(a, b):
    return trim((a[i] if i<len(a) else 0) ^ (b[i] if i<len(b) else 0)
                for i in range(max(len(a),len(b))))


def scale(p, c):
    return trim(mul(a,c) for a in p)


def evaluate(p,x):
    f=0
    for a in reversed(p):
        f=mul(f,x)^a
    return f


def linear_factor(p,x):
    return plus((0,)+tuple(p),scale(p,x))


def annihilator(points):
    out=(1,)
    for point in points:
        out=linear_factor(out,point)
    return out


@cache
def interpolation(points):
    """Lagrange basis as columns. All entries are public."""
    return tuple(scale(basis,power(evaluate(basis,x),-1))
                 for j,x in enumerate(points)
                 for basis in (annihilator(points[:j]+points[j+1:]),))


def interpolate(values, basis, length):
    return trim(xor(mul(v,p[j]) for v,p in zip(values,basis,strict=True)) for j in range(length))


@cache
def kernel(points):
    # Coefficient i of T is sum_j S[j] M[i+j+1].
    # This is the polynomial part of M(X) sum_j S[j] X^(-j-1).
    modulus=annihilator(points)
    return tuple(tuple(xor(mul(modulus[i+j+1],power(x,i)) for i in range(LENGTH-j))
                       for j in range(LENGTH)) for x in points)


def chart(s, points):
    return tuple(xor(mul(a,b) for a,b in zip(row,s,strict=True)) for row in kernel(points))


def product(a,b,method,cost):
    if not a or not b:
        return ()
    size=len(a)+len(b)-1
    if method=="evaluated" and size>=7 and min(len(a),len(b))>1:
        points=tuple(256^i for i in range(size))
        values=[mul(evaluate(a,x),evaluate(b,x)) for x in points]
        cost["merge_products"]+=size
        return interpolate(values,interpolation(points),size)
    out=[0]*size
    cost["merge_products"]+=len(a)*len(b)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]^=mul(x,y)
    return trim(out)


def solve(points, pairs, shifts, cost, method, affine=True, final=False):
    """Two-row interpolation basis, retaining only the required root row."""
    if len(points)==1:
        u,v=pairs[0]
        values=(u,v)
        pivot=min((i for i in range(2) if values[i]),key=lambda i:(shifts[i],i))
        free=1-pivot
        matrix=[[(),()],[(),()]]
        matrix[pivot][pivot]=(points[0],1)
        matrix[free][free]=trim((values[pivot],))
        matrix[free][pivot]=trim((values[free],))
        after=list(shifts)
        after[pivot]+=1
        rows=[matrix[min(range(2),key=lambda i:(after[i],i))]] if final else matrix
        return rows,tuple(after)

    # The 70-point input begins with a 64-point affine subspace. Split it
    # into two clean 32-point halves plus six points without dummy rows.
    part=32 if len(points)==70 else len(points)//2
    left,mid=solve(points[:part],pairs[:part],shifts,cost,method,affine)
    transported=[]
    for y,(u,v) in zip(points[part:],pairs[part:],strict=True):
        a,b=[(evaluate(row[0],y),evaluate(row[1],y)) for row in left]
        if affine:
            assert u==1
            transported.append((a[0]^mul(a[1],v),b[0]^mul(b[1],v)))
            cost["transport_products"]+=2
        else:
            transported.append((mul(a[0],u)^mul(a[1],v),mul(b[0],u)^mul(b[1],v)))
            cost["transport_products"]+=4
    right,after=solve(points[part:],transported,mid,cost,method,False,final)
    out=[]
    for row in right:
        out.append(tuple(plus(product(row[0],left[0][j],method,cost),
                              product(row[1],left[1][j],method,cost)) for j in range(2)))
    return out,after


def recover(raw,points,method,cost):
    t=chart(raw,points)
    (row,),shifts=solve(points,[(1,x) for x in t],(1,0),cost,method,final=True)
    numerator, locator=row
    assert len(locator)-1 == min(shifts) and len(numerator)<len(locator)
    c=power(locator[-1],-1)
    return scale(locator,c),scale(numerator,c)


def expected_pair(roots, amplitudes):
    p=annihilator(roots)
    b=()
    for j,x in enumerate(roots):
        sub=annihilator(roots[:j]+roots[j+1:])
        b=plus(b,scale(sub,mul(x,amplitudes[j])))
    return p,b


def emit_frame(path):
    tape=[]
    rows=[row for weights in kernel(ADD)
          for row in gates.form_rows((i*BITS,c) for i,c in enumerate(weights) if c)]
    gates.linear(tape,rows,range(WIDTH))
    return tape,gates.emit(path,tape,WIDTH,0)


def emit_row_join(path):
    """A selected output row of an evaluated degree-six by degree-six block merge."""
    n=7
    points=tuple(256^i for i in range(2*n-1))
    interp=interpolation(points)
    tape=[]
    width=(6*n+2*len(points))*BITS
    for x,column in zip(points,interp,strict=True):
        for dest in range(2):
            target=[((6*n+dest*len(points)+j)*BITS,w) for j,w in enumerate(column) if w]
            for k in range(2):
                a=[((k*n+j)*BITS,power(x,j)) for j in range(n)]
                b=[(((2+2*k+dest)*n+j)*BITS,power(x,j)) for j in range(n)]
                gates.product(tape,a,b,target)
    return tape, width, gates.emit(path, tape, width, 0)


def emit_schoolbook_join(path):
    n, length = 7, 13
    tape = []
    for dest in range(2):
        for k in range(2):
            for i in range(n):
                for j in range(n):
                    gates.product(tape, [((k*n+i)*BITS, 1)], [((2*n+(2*k+dest)*n+j)*BITS, 1)],
                                  [((6*n+dest*length+i+j)*BITS, 1)])
    return gates.emit(path, tape, (6*n+2*length)*BITS, 0)


def independent_join(rows):
    n=7
    out=rows[6*n:].copy()
    for dest in range(2):
        for k in range(2):
            a=rows[k*n:(k+1)*n]
            start=(2+2*k+dest)*n
            b=rows[start:start+n]
            for i,x in enumerate(a):
                for j,y in enumerate(b):
                    out[dest*(2*n-1)+i+j]^=oracle.product(x,y)
    return rows[:6*n]+out


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("out",type=Path)
    a=cli.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    rng=Random(3701212)
    cases=[]
    for w in range(36):
        for mode in range(4):
            roots,es=oracle.case(rng,w,mode)
            cases.append((oracle.moments(roots,es),expected_pair(roots,es)))
    # X^35+1, supported entirely on one of the old cosets.
    cases.append((oracle.moments(gates.B,[1]*35),expected_pair(gates.B,[1]*35)))
    report={"legal_inputs":len(cases)}
    for label,points,method in (("coset_schoolbook",COSETS,"schoolbook"),
                                ("coset_evaluated",COSETS,"evaluated"),
                                ("additive_schoolbook",ADD,"schoolbook"),
                                ("additive_evaluated",ADD,"evaluated")):
        tallies=Counter()
        highest=0
        modulus = annihilator(points)
        for raw, (locator, moment_numerator) in cases:
            count = Counter()
            actual_p, wb_remainder = recover(raw, points, method, count)
            assert actual_p == locator, (label, raw)
            # The WB remainder and the moment numerator are distinct.
            # P*T = M_A*N + B compares them without using the solver as an oracle.
            t = trim(xor(mul(modulus[i+j+1],raw[j]) for j in range(LENGTH-i))
                     for i in range(LENGTH))
            assert plus(product(t, locator, "schoolbook", Counter()),
                        product(modulus, moment_numerator, "schoolbook", Counter())) == wb_remainder
            tallies.update(count)
            highest=max(highest,count.total())
        report[label]=dict(mean={k:v/len(cases) for k,v in tallies.items()},
                           max_bilinear_products=highest)
        print(label,report[label],flush=True)

    frame, f=emit_frame(a.out/"wb_additive_frame.kmb")
    path=a.out/"wb_additive_frame_inverse.kmb"
    inv=gates.emit(path,list(reversed(frame)),WIDTH,0)
    rows=[]
    for raw,_ in cases:
        t=chart(raw,ADD)
        # Verify the Vandermonde r_a via independent field arithmetic.
        derivative=[v if j%2==0 else 0 for j,v in enumerate(annihilator(ADD)[1:])]
        equiv=[oracle.product(v,oracle.inverse(oracle.product(x,oracle.peval(derivative,x))))
               for x,v in zip(ADD,t,strict=True)]
        assert oracle.moments(ADD,equiv)==list(raw)
        rows.append((oracle.pack(raw),oracle.pack(t),0,0))
    for _ in range(32):
        raw = [rng.randrange(4096) for _ in range(LENGTH)]
        rows.append((oracle.pack(raw), oracle.pack(chart(raw, ADD)), 0, 0))
    join, width, p = emit_row_join(a.out/"evaluated_row_join.kmb")
    schoolbook = emit_schoolbook_join(a.out/"schoolbook_row_join.kmb")
    undo_join = gates.emit(a.out/"evaluated_row_join_inverse.kmb", list(reversed(join)), width, 0)
    tests=[]
    for _ in range(128):
        words=[rng.randrange(4096) for _ in range(width//BITS)]
        tests.append((oracle.pack(words),oracle.pack(independent_join(words)),0,0))
    # Metadata and fixture widths are explicit, including arbitrary dirty outputs.
    import struct
    for label,wi,panel,tape in (("wb_additive_frame",WIDTH,rows,f),
                               ("wb_additive_frame_inverse",WIDTH,[(z,x,b,m) for x,z,b,m in rows],inv),
                               ("schoolbook_row_join", width, tests, schoolbook),
                               ("evaluated_row_join", width, tests, p),
                               ("evaluated_row_join_inverse", width, [(z,x,b,m) for x,z,b,m in tests], undo_join)):
        fixed=a.out/f"{label}.bin"
        with fixed.open("wb") as raw:
            raw.write(struct.pack("<IIII",len(panel),wi,0,wi))
            for x,z,_,m in panel:
                raw.write(x.to_bytes((wi+7)//8,"little"))
                raw.write(z.to_bytes((wi+7)//8,"little"))
                raw.write(bytes([m]))
        result=native.execute(a.out/f"{label}.kmb",fixed,a.out/f"{label}.csv",37)
        assert not any(result["errors"].values()),result
        report[label]=dict(build=tape,native=result)
        print(label,result,flush=True)
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2)+"\n",encoding="ascii")


if __name__=="__main__":
    main()
