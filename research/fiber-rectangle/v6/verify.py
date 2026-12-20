"""Offline integer checks. These are not tests of an asymptotic threshold at n=8."""
from itertools import combinations, permutations, product
from collections import Counter
from math import gcd, prod, comb
from pathlib import Path
import json
from anchors import tests
from fractions import Fraction
from residues import bias, classify
from checkerboard import cells

HERE=Path(__file__).resolve().parent


def check(condition,*details):
    if not condition:
        raise ArithmeticError(details)


def cycles(n, length):
    for subset in combinations(range(n),length):
        for tail in permutations(subset[1:]):
            if tail[0]<tail[-1]:
                seq=(subset[0],)+tail
                yield {tuple(sorted(e)) for e in zip(seq,seq[1:]+seq[:1])}


def direct_census(n):
    # Evaluate each cycle by multiplying signs, with the star at 0 positive.
    bits={e:1<<i for i,e in enumerate(combinations(range(1,n),2))}
    fam=[[sum(bits.get(e,0) for e in C) for C in cycles(n,j)] for j in range(3,n+1)]
    a=[tuple(sum((x&c).bit_count()%2 for c in L) for L in fam) for x in range(1<<len(bits))]
    flip=list(bits.values())+[sum(b for e,b in bits.items() if i in e) for i in range(1,n)]
    def event(data):
        u=v=w=p=q=r=0
        for x,z in enumerate(data):
            near=[data[x^b] for b in flip]
            one=near.count(z)
            two=one+sum(data[x^i^j]==z for i,j in combinations(flip,2))
            pair=sum(comb(k,2) for k in Counter(near+[z]).values())
            u+=one>0;v+=two>0;w+=pair>0;p+=one;q+=two;r+=pair
        return dict(centers_with_hit_r1=u,centers_with_hit_r2=v,centers_with_pair_r1=w,
                    total_hits_r1=p,total_hits_r2=q,total_pairs_r1=r)
    return {'n':n,'labeled_switching_classes':len(a),'exact':event(a),
            'mod3':event([tuple(x%3 for x in z) for z in a]),'distinct_vectors':len(set(a))}


def square_direct():
    # Four inside vertices, four outside. A positive edge from vertex 0 to
    # each outside vertex can be fixed by switching, giving 2^18 assignments.
    mask={(0,1),(1,2),(2,3),(0,3)}
    variable={e:1<<i for i,e in enumerate(e for e in combinations(range(1,8),2) if e[1]>=4)}
    cx=[[sum(variable.get(e,0) for e in C) for C in cycles(8,j) if len(mask & C)%2] for j in (3,4)]
    def value(x,forms):
        return sum((-1)**((x&c).bit_count()) for c in forms)
    hits=Counter()
    for x in range(1<<len(variable)):
        if value(x,cx[0])==0:
            hits[value(x,cx[1])]+=1
    mass,den,parity=cells(4)
    check(den == 1<<len(variable),mass,den)
    check([hits[0],hits[4]]==mass)
    check([sum(v for y,v in hits.items() if y%8==d) for d in (0,4)]==[64*t for t in parity])
    return {'assignments':den,'hits_00_04':mass,'triangle_0':sum(hits.values())}


def scalar_lattices():
    # Verify the lattice indices independently by taking the gcd of all
    # differences, for every internal sign pattern and nonempty edit on 4 vertices.
    h=4
    E=list(combinations(range(h),2))
    types=list(product((-1,1),repeat=h))
    result=Counter()
    for state in product((-1,0,1),repeat=len(E)):
        if not any(state):continue
        coeff=[(u,v,w) for (u,v),w in zip(E,state) if w]
        odd=any(sum(i in (u,v) for u,v,_ in coeff)%2 for i in range(h))
        A=[sum(w*z[u]*z[v] for u,v,w in coeff) for z in types]
        L3=gcd(*(x-A[0] for x in A))
        L4=gcd(*(2*sum(w*(z[u]*t[v]+z[v]*t[u]) for u,v,w in coeff) for z,t in product(types,repeat=2)))
        check(L3==(2 if odd else 4) and L4==(4 if odd or len(coeff)%2 else 8))
        result[L3,L4]+=1
    return {str(k):v for k,v in sorted(result.items())}


def anchor_minor():
    src=json.loads((HERE/'example.json').read_text());result=tests(**src)
    check(result['independent'])
    check(not tests(10,[[],[(0,1)],[(0,2)],[(0,1),(0,2)]])['independent'])
    def det(A):
        if len(A)==1:return A[0][0]
        return sum((-1)**j*a*det([r[:j]+r[j+1:] for r in A[1:]]) for j,a in enumerate(A[0]))
    # For each bit matrix of order 1, 2, 3 with odd determinant, verify
    # the odd part of the sign minor equals 1. This fails at order 4.
    invertible=[]
    for s in (1,2,3):
        num=0
        for seq in product((0,1),repeat=s*s):
            rows=[list(seq[i:i+s]) for i in range(0,len(seq),s)]
            if det(rows)%2:
                num+=1
                sign=[[1]*(s+1)]+[[1]+[1-2*t for t in row] for row in rows]
                check(abs(det(sign))==2**s)
        invertible.append(num)
    check(abs(det([[int(i!=j) for j in range(4)] for i in range(4)]))==3)
    return {'nonsingular_bits_sizes_1_2_3':invertible,'example_rank':result['affine_rank']}


def validate_layers():
    summary=[]
    for m,h in [(1,4),(2,3),(3,2),(4,2)]:
        n=m*h+2
        layers=[[0]]+[list(range(2+i*h,2+(i+1)*h)) for i in range(m)]+[[1]]
        groups=[{tuple(sorted(pair)) for pair in product(a,b)} for a,b in zip(layers,layers[1:])]
        survivors=0
        for j in range(3,m+3):
            for C in cycles(n,j):
                if all(C&G for G in groups):
                    check(j==m+2 and (0,1) in C and all(len(C&G)==1 for G in groups))
                    survivors+=1
        check(survivors==h**m)
        summary.append([m,h,survivors])
    return summary


def quadratic_checks():
    h=4
    edges=list(combinations(range(h),2))
    count=0
    for bits in range(1<<len(edges)):
        pairs={e for i,e in enumerate(edges) if (bits>>i)&1}
        for a in range(1<<h):
            linear={i for i in range(h) if a>>i&1}
            for c in (0,1):
                total=sum((-1)**(c+sum(x[i] for i in linear)+sum(x[i]*x[j] for i,j in pairs))
                          for x in product((0,1),repeat=h))
                check(bias(c,linear,pairs)==Fraction(total,1<<h))
                count+=1
    chart=classify(**json.loads((HERE/'square.json').read_text()))
    check(chart['rectangle_weights']=={0:'3/4',4:'1/4'})
    return {'polynomials':count,'square_weights':chart['rectangle_weights']}


def perturbation_checks():
    # Every nonempty core edit, every signing of a three-vertex core,
    # every assignment on the remaining edges of K5 (no quotient).
    E=list(combinations(range(5),2))
    inside=list(combinations(range(3),2))
    families={j:list(cycles(5,j)) for j in (3,4)}
    idx={e:1<<i for i,e in enumerate(E)}
    tested=0
    for flipbits in range(1,1<<len(inside)):
        F={e for i,e in enumerate(inside) if flipbits>>i&1}
        forms={j:[sum(idx[e] for e in c) for c in fam if len(c&F)%2] for j,fam in families.items()}
        for x in range(1<<len(E)):
            def sign(i,j):return -1 if x&idx[tuple(sorted((i,j)))] else 1
            def changed(i,j):return tuple(sorted((i,j))) in F
            def A(z):return sum(sign(i,j)*z[i]*z[j] for i,j in F)
            def B(z):
                return sum(sign(i,j)*sign(j,k)*z[i]*z[k]
                           for i,j,k in permutations(range(3)) if i<k and changed(i,j)!=changed(j,k))
            u,v=([sign(i,r) for i in range(3)] for r in (3,4))
            internal=prod(sign(i,j) for i,j in inside)*(len(F)%2)
            t=internal+A(u)+A(v)
            c=B(u)+B(v)+(A([a+b for a,b in zip(u,v)])-A(u)-A(v))*sign(3,4)
            actual=[sum((-1)**((x&mask).bit_count()) for mask in forms[j]) for j in (3,4)]
            check(actual==[t,c] and (c-2*t)%4==0)
            tested+=1
    return tested


def mixed_checks():
    # Test the discrete rectangle in mask space and the cubic star obstruction.
    n=5
    bits={e:1<<i for i,e in enumerate(combinations(range(n),2))}
    mask=[bits[0,i] for i in (1,2,3)]
    triple=mask[0]+mask[1]+bits[1,2]
    tests=0
    for j in (3,4,5):
        family=[sum(bits[e] for e in C) for C in cycles(n,j)]
        table=[sum((x&c).bit_count()%2 for c in family) for x in range(1<<len(bits))]
        for x,count in enumerate(table):
            def delta(e,f):return count-table[x^e]-table[x^f]+table[x^e^f]
            if j==3:
                check(delta(*mask[:2])==-2*(-1)**(int(x&triple).bit_count()))
                check(delta(mask[0],bits[2,3])==0)
            check(sum((-1)**len(sub)*table[x^sum(sub)] for k in range(4)
                      for sub in combinations(mask,k))==0)
            tests+=1
    return tests


def main():
    records=json.loads((HERE/'census.json').read_text())
    check([z['n'] for z in records]==list(range(4,9)))
    for z in records:
        if z['n']<=6:check(z==direct_census(z['n']))
        for field in ('exact','mod3'):check(z[field]['total_hits_r2']==z[field]['total_pairs_r1'])
        check(z['exact']['centers_with_hit_r1']<=z['mod3']['centers_with_hit_r1'])
    check([z['distinct_vectors'] for z in records]==[3,7,16,54,233])
    print(json.dumps({'mixed_star_K5':mixed_checks(),'direct_census_n':[4,5,6], 'layers_m_h_survivors':validate_layers(),
        'gauss':quadratic_checks(),'direct_K5_edits':perturbation_checks(),'minors':anchor_minor(),'square_direct':square_direct(),'lattice_index_counts':scalar_lattices()},indent=2))


if __name__=='__main__':main()
