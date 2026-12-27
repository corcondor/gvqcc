"""Search for deletions whose complete value changes can be confined to one group.

Every cached product is a column on the two reachable endpoint tapes. A
shortened group codeword can replace a physical CCX if its own product
coefficient is one and its target direction is an invariant output direction.
"""
import argparse
import json
import sys
from pathlib import Path

from history_transport import factors, shorten


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('family',type=Path)
    p.add_argument('report',type=Path)
    args=p.parse_args()
    rows=[]
    for k in range(15):
        n,reps,tab=factors(args.family,k)
        # factors() transports the five low bits of each seven-bit word.
        # Extend with parity-preserving flips of both high bits in a lane.
        from verify_flexible import parse
        c=parse(args.family/f'angle_k_{k}.kmb')
        tags=[(1<<(q-11)//7) if 11<=q<46 and (q-11)%7 in (5,6) else 0 for q in range(128)]
        available={}
        step_to_col={rec[0]:j for j,rec in enumerate(reps) if rec[1]=='product'}
        for pos,(op,qs,_,_) in enumerate(c['ops']):
            if op==33:
                tags[qs[1]]^=tags[qs[0]]
            elif op==34:
                i,j=qs;tags[i],tags[j]=tags[j],tags[i]
            elif op==80:
                if tags[qs[0]]: raise ValueError('data direction reached HMR')
            elif op==49:
                a,b,dest=qs
                if tags[a] or tags[b]: raise ValueError('data direction reached control')
                col=step_to_col[pos]
                dr=[v|(t<<35) for v,t in zip(reps[col][3],tags)]
                # Solve T*d = e_dest. Track the equation at the destination last.
                eq=[]
                for q in list(range(dest))+list(range(dest+1,128))+[dest]:
                    eq.append((dr[q],int(q==dest)))
                basis={};ok=True
                for x,y in eq:
                    while x:
                        j=x.bit_length()-1
                        if j not in basis: basis[j]=(x,y);break
                        z,t=basis[j];x^=z;y^=t
                    if not x and y:ok=False;break
                if ok:
                    bs=0
                    for j,(x,y) in sorted(basis.items()):
                        bs|=(y^((x&bs).bit_count()%2))<<j
                    available[col]=(pos,bs)
        found=[]
        for g in range(9):
            basis=shorten(tab,n,g)
            supported=0
            for m,coef in basis:supported|=coef
            for col,(pos,d) in available.items():
                if supported>>col&1:
                    masks=[(m,coef) for m,coef in basis if coef>>col&1]
                    best=min(masks,key=lambda a:a[0].bit_count())
                    # Weight descent within the affine hyperplane coeff[col]=1.
                    for _ in range(5):
                        before=best
                        for m,cf in basis:
                            if not cf>>col&1 and (best[0]^m).bit_count()<best[0].bit_count():
                                best=(best[0]^m,best[1]^cf)
                        if before==best:break
                    found.append(dict(group=g,position=pos,product_column=col,direction=hex(d),rows=[j for j in range(n) if best[0]>>j&1],certificate=hex(best[1])))
        rows.append(dict(bank=k,eligible=len(available),removable=found))
        print(k,len(available),len(found),min([len(x['rows']) for x in found],default=None),flush=True)
    args.report.write_text(json.dumps(rows,indent=2)+'\n')


if __name__=='__main__':
    main()
